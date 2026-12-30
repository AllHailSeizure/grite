"""Summarize the independent pinned ipole HDF5 output, not a GRITE fit."""
import argparse,hashlib,json,re
from pathlib import Path
import h5py,numpy as np
from scipy.ndimage import gaussian_filter

REV="7f7a482cf91125aeeeb9c431485bba680e8941d7"
def scalar(f,key):return np.asarray(f[key][()]).item()
def metrics(s):
    I,Q,U,V=np.moveaxis(s[:,:,:4],-1,0)
    flux=float(I.sum())
    if not np.isfinite(s).all() or np.any(I<0) or flux<=0:
        raise ValueError("invalid image")
    if np.max(np.linalg.norm(s[:,:,1:4],axis=-1)-I)>1e-8*np.max(I):
        raise ValueError("reference violates Stokes cone")
    q=float(Q.sum());u=float(U.sum());v=float(V.sum())
    return {"flux_Jy":flux,"net_linear_pct":100*np.hypot(q,u)/flux,
            "net_circular_pct":100*v/flux,"mean_linear_pct":100*np.hypot(Q,U).sum()/flux,
            "net_evpa_deg":float(np.degrees(.5*np.arctan2(u,q))),
            "summed_Q_Jy":q,"summed_U_Jy":u,"summed_V_Jy":v}
def analyze(path,source):
    with h5py.File(path,"r") as f:
        ref=scalar(f,"header/githash")
        if isinstance(ref,bytes):ref=ref.decode("ascii").strip("\x00")
        tag=re.search(r"(?:^|-g)([a-f0-9]{7,40})$",str(ref))
        if not tag or not REV.startswith(tag.group(1)):raise ValueError("wrong ipole revision")
        evpa=scalar(f,"header/evpa_0")
        if isinstance(evpa,bytes):evpa=evpa.decode("ascii").strip("\x00")
        if evpa!="N":raise ValueError("expected N=0 EVPA convention")
        n=80 if source=="thin-disk" else 160
        p=np.asarray(f["pol"][()])[:,:,:4]
        if p.shape!=(n,n,4):raise ValueError("wrong ipole pixel grid")
        scale=float(scalar(f,"header/scale"))
        s=p*scale
        data=metrics(s)
        np.testing.assert_allclose(data["flux_Jy"],scalar(f,"Ftot"),rtol=1e-10)
        fov=float(scalar(f,"header/camera/fovx_dsource"))
        sigma_px=20/(2*np.sqrt(2*np.log(2)))/(fov/n)
        blurred=np.stack([gaussian_filter(s[:,:,i],sigma_px,mode="constant",cval=0) for i in range(4)],axis=2)
        if source=="thin-disk" and np.any(s[:,:,3]!=0):raise ValueError("thin disk V must vanish")
        with path.open("rb") as inp:sha=hashlib.file_digest(inp,"sha256").hexdigest()
        return {"source":source,"ipole_revision":REV,"output_file_sha256":sha,
            "native_shape_xy_stokes":list(s.shape),"evpa_zero":evpa,"fov_uas":fov,
            "scale_Jy_per_intensity":scale,"raw":data,
            "gaussian_20uas_zero_boundary":metrics(blurred),
            "limits":"No beta2: requires separately matched image centering and annulus; no comparison or fit to GRITE."}
if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("input",type=Path);parser.add_argument("--source",choices=["sane","thin-disk"],required=True)
    args=parser.parse_args()
    r=analyze(args.input,args.source)
    result=args.input.with_suffix(".json")
    result.write_text(json.dumps(r,indent=2)+"\n")
    print(json.dumps(r,indent=2))
