"""Reproduce the public author's historical REx/beta2 diagnostic.

Development only; supply exact public source checkouts, and the independently
rendered SANE HDF5. Does not claim the unavailable private 2023 caller
overrides were identical. Requires historical compatible dependencies;
actual run NumPy1.26.4/SciPy1.13.1/Astropy6.1.7.
"""
import argparse,json,hashlib,sys,subprocess
from pathlib import Path
parser=argparse.ArgumentParser()
parser.add_argument("hdf5",type=Path)
parser.add_argument("imtools_checkout",type=Path)
parser.add_argument("ehtim_checkout",type=Path)
parser.add_argument("--output",type=Path,default=Path("historical_beta2.json"))
args=parser.parse_args()
for path,revision in [(args.imtools_checkout,"50f2629a4f5e8f62db2ec4813a3e18bf3cc27328"),
                      (args.ehtim_checkout,"94a78c717ed53ac04e458cf76531d2393fef1f62")]:
    actual=subprocess.check_output(["git","-C",str(path),"rev-parse","HEAD"],text=True).strip()
    if actual!=revision or subprocess.check_output(["git","-C",str(path),"status","--porcelain"],text=True).strip():
        raise ValueError("wrong or modified historical source checkout")
sys.path.insert(0,str(args.ehtim_checkout.resolve()))
import numpy as np, scipy, astropy
# Historical package imports NumPy aliases removed after 1.23; exact compatibility only.
for k,v in {"bool":bool,"int":int,"float":float,"complex":complex,"object":object,"str":str}.items():
    if k not in np.__dict__: setattr(np,k,v)
import types
# Initialize the real package path without importing unrelated plotting extras.
imtools=types.ModuleType("imtools"); imtools.__path__=[str((args.imtools_checkout/"imtools").resolve())]; sys.modules["imtools"]=imtools
from imtools.io import read_image
from imtools.pmodes import get_rex_profile,pmodes
from imtools.ehtim_compat import to_eht_im
import ehtim as eh
f=args.hdf5.resolve()
if hashlib.sha256(f.read_bytes()).hexdigest()!="453daa73be42241dd2e26faa1a7e49e57b38dd0653c07386ca07f9957be2bcb9":
    raise ValueError("wrong frozen SANE output")
im=read_image(str(f))
print("h5 sha", hashlib.sha256(f.read_bytes()).hexdigest(), flush=True)
print("versions",np.__version__,scipy.__version__,astropy.__version__,flush=True)
print("native",im.nx,im.fov_muas_x,im.evpa_0,im.flux(),flush=True)
pp=get_rex_profile(im,blur=20,verbose=True)
diam=float(pp.RingSize1[0]);width=float(pp.RingWidth[0])
rmin=(diam-2*width)/2.;rmax=(diam+2*width)/2.
b=pmodes(pp.im_center,ms=2,r_min=rmin,r_max=rmax,verbose=True)
record=dict(method="Historical public imtools default diagnostic; exact private comparison caller options unverified",
  imtools_revision="50f2629a4f5e8f62db2ec4813a3e18bf3cc27328",ehtim_revision="94a78c717ed53ac04e458cf76531d2393fef1f62",
  raw_sha256=hashlib.sha256(f.read_bytes()).hexdigest(), numpy=np.__version__, scipy=scipy.__version__, astropy=astropy.__version__,
  blur_fwhm_uas=20.,width_coeff=2.,x0=float(pp.x0),y0=float(pp.y0),diameter_uas=diam,width_uas=width,rmin_uas=rmin,rmax_uas=rmax,
  centered_npix=int(pp.im_center.xdim),centered_fov_uas=float(pp.im_center.fovx()/eh.RADPERUAS),
  real=float(b.real),imag=float(b.imag),magnitude=float(abs(b)),phase_deg=float(np.angle(b,deg=True)),
  published_ipole_IL=dict(magnitude=.28165,phase_deg=-20.307),
  numpy_compat_shim="restore pre-1.24 deprecated dtype aliases bool/int/float/complex/object/str",plotting_import_shim="skip imtools package root plotting exports; import unchanged io/image/pmodes modules",match_claim=False)
print(json.dumps(record,indent=2))
args.output.write_text(json.dumps(record,indent=2)+"\n")
