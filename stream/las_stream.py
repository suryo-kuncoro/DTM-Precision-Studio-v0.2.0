"""Bounded-memory LAS/LAZ input tiling and transformation. No full-file read."""
import argparse
import csv
import copy
import json
import math
import os
from pathlib import Path
import sys
import shutil
from datetime import datetime


def log(msg):
    line='[STREAM] '+msg
    print(line, flush=True)
    path=os.environ.get('LIDR_STREAM_LOG')
    if path:
        with open(path,'a',encoding='utf-8') as f: f.write(datetime.now().isoformat(timespec='seconds')+' '+line+'\n')


def libs():
    import laspy
    import numpy as np
    return laspy, np


def check_header(h):
    if h.point_format.id in (4, 5, 9, 10):
        raise ValueError('Waveform LAS point formats are not supported by the streaming writer.')
    if h.point_count <= 0:
        raise ValueError('Empty LAS header.')


def split(input_file, output_dir, tile, batch, limit):
    laspy, np = libs()
    root = Path(output_dir)
    root.mkdir(parents=True, exist_ok=False)
    counts = {}
    with laspy.open(input_file) as r:
        h = r.header
        check_header(h)
        total = int(h.point_count)
        done = 0
        required = total * h.point_format.size
        free = shutil.disk_usage(root).free
        log(f'Raw LAS minimum disk: {required/1e9:.2f} GB; free: {free/1e9:.2f} GB (normalized/raster need extra).')
        if free < required + 10000000: raise ValueError('Not enough free disk for uncompressed raw tiles.')
        log(f'Input: {total:,} points; tile {tile} m; batch {batch:,}')
        for points in r.chunk_iterator(batch):
            x = np.floor(np.asarray(points.x) / tile).astype(np.int64)
            y = np.floor(np.asarray(points.y) / tile).astype(np.int64)
            order = np.lexsort((y, x))
            xs, ys = x[order], y[order]
            edges = np.r_[0, np.flatnonzero((xs[1:] != xs[:-1]) | (ys[1:] != ys[:-1])) + 1, len(order)]
            for a, b in zip(edges[:-1], edges[1:]):
                key = (int(xs[a]), int(ys[a]))
                count = counts.get(key, 0) + int(b-a)
                if count > limit:
                    raise ValueError(f'Tile {key} exceeds {limit:,} points; reduce tile size. Partial tiles are not a valid package.')
                dst = root / f'tile_{key[0]}_{key[1]}.las'
                subset = points[order[a:b]]
                if dst.exists():
                    with laspy.open(dst, mode='a') as w:
                        w.append_points(subset)
                else:
                    with laspy.open(dst, mode='w', header=copy.deepcopy(h), do_compress=False) as w:
                        w.write_points(subset)
                        if h.evlrs:
                            w.write_evlrs(h.evlrs)
                counts[key] = count
            done += len(points)
            log(f'Tiling {done:,}/{total:,} ({100*done/total:.2f}%) | {len(counts):,} tiles')
        if done != total or sum(counts.values()) != total:
            raise ValueError('Point count mismatch after streaming split.')
    # Verify each on-disk header. A manifest is a completion marker.
    tmp = root / 'tiles.tmp'
    with tmp.open('w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f)
        writer.writerow(['ix', 'iy', 'n', 'file'])
        for (x,y), n in sorted(counts.items()):
            name = f'tile_{x}_{y}.las'
            with laspy.open(root/name) as r:
                if int(r.header.point_count) != n:
                    raise ValueError(f'Tile header mismatch: {name}')
            writer.writerow([x, y, n, name])
    tmp.replace(root/'tiles.csv')
    log(f'Split complete: {done:,} points across {len(counts):,} tiles')


def transform(source, master, destination, config, batch):
    laspy, np = libs()
    spec = json.loads(Path(config).read_text(encoding='utf-8'))
    A = np.array(spec['A'], dtype=float).reshape(3,3)
    t = np.array(spec['translation'], dtype=float).reshape(3)
    if not np.isfinite(A).all() or not np.isfinite(t).all():
        raise ValueError('Invalid transform coefficients.')
    dst = Path(destination)
    temp = dst.with_name(dst.stem + '.partial' + dst.suffix)
    if dst.exists() or temp.exists():
        raise ValueError('Output already exists.')
    with laspy.open(master) as m, laspy.open(source) as r:
        h = copy.deepcopy(r.header)
        check_header(h)
        src_crs, ref_crs = h.parse_crs(), m.header.parse_crs()
        if src_crs is None or ref_crs is None or not src_crs.equals(ref_crs):
            raise ValueError('Streaming registration requires matching, explicit CRS on target and master.')
        corners = np.array([[x,y,z] for x in (h.mins[0],h.maxs[0]) for y in (h.mins[1],h.maxs[1]) for z in (h.mins[2],h.maxs[2])])
        bounds = corners @ A.T + t
        h.offsets = (bounds.min(axis=0) + bounds.max(axis=0))/2
        if np.any((bounds.max(axis=0)-bounds.min(axis=0))/2/h.scales >= 2147483646):
            raise ValueError('Transformed extent cannot fit signed 32-bit LAS XYZ at original scale; review CRS/scale.')
        total = int(r.header.point_count)
        done = 0
        with laspy.open(temp, mode='w', header=h) as w:
            for pts in r.chunk_iterator(batch):
                xyz = np.column_stack((np.asarray(pts.x),np.asarray(pts.y),np.asarray(pts.z))) @ A.T + t
                if not np.isfinite(xyz).all() or np.max(np.abs((xyz-h.offsets)/h.scales)) >= 2147483647:
                    raise ValueError('Transformed XYZ exceeds LAS storage range.')
                out = laspy.ScaleAwarePointRecord(pts.array.copy(), h.point_format, h.scales, h.offsets)
                out.x, out.y, out.z = xyz[:,0], xyz[:,1], xyz[:,2]
                w.write_points(out)
                done += len(pts)
                log(f'Transform {done:,}/{total:,} ({100*done/total:.2f}%)')
            if h.evlrs:
                w.write_evlrs(h.evlrs)
        if done != total:
            raise ValueError('Point count mismatch after transform.')
    with laspy.open(temp) as r:
        if int(r.header.point_count) != total:
            raise ValueError('Output header point count mismatch.')
    temp.replace(dst)
    log(f'Registration stream complete: {done:,} points')


def inspect_header(source, output):
    laspy, _ = libs()
    with laspy.open(source) as reader:
        h = reader.header
        check_header(h)
        crs = h.parse_crs()
        result = dict(points=str(int(h.point_count)), crs_wkt=crs.to_wkt() if crs else None,
                      scales=list(map(float,h.scales)), point_format=int(h.point_format.id))
    Path(output).write_text(json.dumps(result),encoding='utf-8')


def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest='mode', required=True)
    s = sub.add_parser('split'); s.add_argument('input'); s.add_argument('output'); s.add_argument('--tile',type=float,required=True); s.add_argument('--batch',type=int,default=500000); s.add_argument('--limit',type=int,required=True)
    t = sub.add_parser('transform'); t.add_argument('input'); t.add_argument('master'); t.add_argument('output'); t.add_argument('config'); t.add_argument('--batch',type=int,default=500000)
    sub.add_parser('check')
    i = sub.add_parser('inspect'); i.add_argument('input'); i.add_argument('output')
    a = p.parse_args()
    if a.mode == 'check':
        laspy,np = libs(); import lazrs,pyproj; log(f'laspy {laspy.__version__}; numpy {np.__version__}; LAZ/CRS ready'); return
    if a.mode == 'inspect':
        inspect_header(a.input,a.output); return
    if not 1 <= a.batch <= 2000000: raise ValueError('Streaming batch must be 1..2,000,000.')
    if a.mode == 'split':
        if not math.isfinite(a.tile) or a.tile <= 0 or not 1 <= a.limit <= 100000000: raise ValueError('Invalid tile parameters.')
        split(a.input,a.output,a.tile,a.batch,a.limit)
    else: transform(a.input,a.master,a.output,a.config,a.batch)

if __name__ == '__main__':
    try: main()
    except Exception as e:
        log('ERROR: '+str(e))
        print('[STREAM ERROR] ' + str(e), file=sys.stderr, flush=True)
        sys.exit(1)
