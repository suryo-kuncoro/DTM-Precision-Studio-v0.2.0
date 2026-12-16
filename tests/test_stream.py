"""CI: real LAS/LAZ streaming and non-symmetric rigid transform, multiple append batches."""
from pathlib import Path
import csv,json,sys,tempfile,subprocess
import numpy as np
import laspy
from pyproj import CRS

exe=Path(sys.argv[1]).resolve()
def call(*a):
    subprocess.run([str(exe),*map(str,a)],check=True)
with tempfile.TemporaryDirectory(prefix='sawit stream ') as d:
    d=Path(d); h=laspy.LasHeader(point_format=6,version='1.4');h.scales=np.array([.001]*3);h.offsets=np.array([500000,9200000,0]);h.add_crs(CRS.from_epsg(32748));src=laspy.LasData(h)
    xyz=np.array([[500099.999,9200010,1],[500100,9200010,2],[500100.001,9200010,3],[500050,9200000,4],[500100,9200011,5],[500099.999,9200012,6]])
    src.x,src.y,src.z=xyz.T;src.intensity=np.arange(len(xyz),dtype=np.uint16)+1
    inp=d/'input cloud.laz';src.write(inp);call('check');meta=d/'header.json';call('inspect',inp,meta);info=json.loads(meta.read_text());assert info['points']==str(len(xyz));assert CRS.from_wkt(info['crs_wkt']).to_epsg()==32748;call('split',inp,d/'raw tiles','--tile',100,'--batch',2,'--limit',100)
    rows=list(csv.DictReader((d/'raw tiles'/'tiles.csv').open()));assert sum(int(r['n']) for r in rows)==len(xyz)
    ids=[]
    for r in rows:
        q=laspy.read(d/'raw tiles'/r['file']); assert q.header.parse_crs().to_epsg()==32748
        assert len(q.points)==int(r['n']);assert (np.floor(np.asarray(q.x)/100)==int(r['ix'])).all();ids.extend(q.intensity.tolist())
    assert sorted(ids)==list(range(1,len(xyz)+1))
    A=np.array([[0,-1,0],[1,0,0],[0,0,1]],dtype=float);t=np.array([9700000,8700000,1.25]);spec=d/'fit.json';spec.write_text(json.dumps(dict(A=A.tolist(),translation=t.tolist())))
    dest=d/'registered.laz';call('transform',inp,inp,dest,spec,'--batch',2);q=laspy.read(dest)
    assert len(q.points)==len(xyz);assert np.allclose(np.column_stack([q.x,q.y,q.z]),xyz@A.T+t,atol=.001,rtol=0);assert np.array_equal(q.intensity,src.intensity);assert q.header.parse_crs().to_epsg()==32748
    result=subprocess.run([str(exe),'split',str(inp),str(d/'fail'),'--tile','100','--batch','2','--limit','1']);assert result.returncode!=0;assert not (d/'fail'/'tiles.csv').exists()
print('Streaming LAS/LAZ split, append, transform and cap tests passed.')
