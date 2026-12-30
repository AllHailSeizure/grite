"""Convert exact MKS benchmark to the native GRITE portable snapshot.

Development-only h5py/NumPy. Float32 source values are promoted to float64
before exact round-trip decimal serialization. No rescaling or reordering.
"""
from pathlib import Path
import argparse,hashlib,json
import h5py,numpy as np
SHA="c2d1dfdc8c92320ec77d22953f55c2b5d71b685496f5199c73a1280f20a0d537"
def digest(path):
    with Path(path).open("rb") as handle:return hashlib.file_digest(handle,"sha256").hexdigest()
def convert(source,target):
    source=Path(source);target=Path(target)
    assert source.stat().st_size==302010648 and digest(source)==SHA
    with h5py.File(source,"r") as f, target.open("w",encoding="ascii",newline="\n") as out:
        p=f["prims"];h=f["header"];g=h["geom"];m=g["mks"]
        assert p.shape==(288,128,128,8)
        assert f["t"][()]==4501.677840911209
        assert m["a"][()]==.9375
        assert tuple(h["prim_names"][()])==(b"RHO",b"UU",b"U1",b"U2",b"U3",b"B1",b"B2",b"B3")
        fields=[
           "GRITE-SNAPSHOT-1",
           f"mks {m['a'][()]:.17g} {m['hslope'][()]:.17g} 0 .82 14 .5",
           "6200000000 1.672e26",
           "288 128 128",
           " ".join(f"{g['startx'+str(i)][()]:.17g}" for i in range(1,4)),
           " ".join(f"{g['dx'+str(i)][()]:.17g}" for i in range(1,4)),
           f"{m['r_in'][()]:.17g} {m['r_out'][()]:.17g} {h['gam'][()]:.17g}",
        ]
        out.write("\n".join(fields)+"\n")
        for i in range(p.shape[0]):
            cells=np.asarray(p[i],dtype=np.float64).reshape(-1,8)
            assert np.isfinite(cells).all() and (cells[:,:2]>=0).all()
            np.savetxt(out,cells,fmt="%.17g")
    print(json.dumps({"source_sha256":SHA,"portable_sha256":digest(target),
          "portable_bytes":target.stat().st_size,"shape":[288,128,128,8],"time_M":4501.677840911209}))
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("source");ap.add_argument("target")
    a=ap.parse_args();convert(a.source,a.target)
