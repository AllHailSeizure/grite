"""Compare frozen Prather et al. 2023 thin-disk reference without fitting.

Inputs: two native GRITE JSON images and one independent pinned ipole HDF5.
Requires optional NumPy/SciPy/h5py. This reports per-Stokes residuals; it does
not turn the resulting discrepancies into a post-hoc pass threshold.
"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.ndimage import gaussian_filter

IPOLE = "7f7a482cf91125aeeeb9c431485bba680e8941d7"
N = 80
CONTROLS = {
    "a": .99, "r_out_m": 100., "camera_radius_m": 10000., "theta_deg": 75.,
    "phi_deg": 0., "fov_m": 40., "size": N, "mass_msun": 10.,
    "mdot_over_Ledd_c2": .1, "nu_obs_hz": 2.417989e17, "color_factor": 1.8,
}


def sha(path):
    with Path(path).open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def validate_image(image):
    if image.shape != (N, N, 4) or not np.isfinite(image).all():
        raise ValueError("invalid frozen Stokes image")
    if np.any(image[:, :, 0] < 0.) or np.any(image[:, :, 3] != 0.):
        raise ValueError("thin disk has negative I or nonzero V")
    if np.any(np.linalg.norm(image[:, :, 1:], axis=-1) > image[:, :, 0] * (1+1e-10)):
        raise ValueError("thin-disk image violates Stokes cone")


def native(path):
    data = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    if (data["command"] != "polarized-thin-disc" or data["shape"] != [N,N] or
            data["stokes_order"] != ["I","Q","U","V"] or
            data["pixel_order"] != "row-major; beta decreasing, alpha increasing" or
            data["basis"] != "projected observer azimuthal e1; right-handed with future photon direction" or
            data["intensity_unit"] != "erg s^-1 cm^-2 Hz^-1 sr^-1"):
        raise ValueError("wrong native command, coordinate or Stokes convention")
    for key,value in CONTROLS.items():
        if data["input"][key]!=value:
            raise ValueError(f"wrong native frozen control: {key}")
    image = np.asarray(data["stokes_nu_cgs"]).reshape(N,N,4)
    # GRITE's own explicit CGS constants, distance of frozen reference 0.05 pc.
    rg = 6.6743e-8 * 10 * 1.98847e33 / (2.99792458e10**2)
    scale = (40 * rg / N / (.05 * 3.0856775814913673e18))**2 / 1e-23
    image = image * scale
    # ipole qu_conv=0 makes N the zero-EVPA basis rather than horizontal;
    # a 90-degree screen basis change negates both Q and U, not V.
    image[:,:,1:3] *= -1
    validate_image(image)
    if len(data["stop"])!=N*N or set(data["stop"])-{"disc","capture","escape"}:
        raise ValueError("incomplete native image")
    return data, image, scale


def ipole(path):
    with h5py.File(path,"r") as f:
        h=f["header"]
        if not IPOLE.startswith(h["githash"][()].decode()) or h["evpa_0"][()]!=b"N":
            raise ValueError("wrong pinned ipole revision or basis")
        for key,value in {
            "a":.99,"camera/nx":N,"camera/ny":N,"camera/dx":40.,
            "camera/dy":40.,"camera/thetacam":75.,"camera/phicam":0.,
            "camera/rcam":10000.,"camera/xoff":.01,"camera/yoff":0.,
            "camera/rotcam":0.,"freqcgs":2.417989e17,
        }.items():
            if h[key][()]!=value:
                raise ValueError(f"wrong frozen ipole control: {key}")
        np.testing.assert_allclose(h["dsource"][()],.05*3.0856775814913673e18,rtol=1e-6)
        np.testing.assert_allclose(h["Mdot"][()],.1*4*np.pi*6.6743e-8*10*1.98847e33*1.67262192369e-24/(6.6524587321e-25*2.99792458e10),rtol=1e-3)
        scale=float(h["scale"][()])
        raw=np.asarray(f["pol"][()])[:,:,:4]*scale
        # Pinned model_geodesics.c init_XK: future photon components along
        # image axes grow with i and j; model_tetrads.c uses +theta trial
        # (future momentum toward south, apparent sky toward north) and
        # right-handed remaining axis -phi. Native backwards look is
        # +phi for increasing columns and -theta for increasing beta.
        # Thus native top row is largest j; native column increases with i.
        # HDF5 dimensions are (i,j,Stokes). No fitted shifts or reflections.
        image=raw.transpose(1,0,2)[::-1,:,:]
        validate_image(image)
        np.testing.assert_allclose(image[:,:,0].sum(),f["Ftot"][()],rtol=1e-10)
        return image,scale,float(h["camera/fovx_dsource"][()])


def metrics(image):
    I,Q,U,V=image.sum((0,1))
    return {"flux_Jy":float(I),"net_linear_pct":float(np.hypot(Q,U)/I*100),
            "net_evpa_deg":float(.5*np.degrees(np.arctan2(U,Q))),
            "net_circular_pct":float(V/I*100),
            "mean_linear_pct":float(np.hypot(image[:,:,1],image[:,:,2]).sum()/I*100),
            "summed_Jy":[float(v) for v in (I,Q,U,V)]}


def normalized_l2(image,ref):
    return (np.linalg.norm(image-ref,axis=(0,1))/np.linalg.norm(ref[:,:,0])).tolist()


def compare(coarse_path,fine_path,reference_path):
    coarse, A, scale=native(coarse_path)
    fine, B, scale2=native(fine_path)
    if (scale!=scale2 or coarse["engine_revision"]!=fine["engine_revision"] or
            not fine["input"]["max_step"]<coarse["input"]["max_step"] or
            fine["input"]["rtol"]>coarse["input"]["rtol"] or
            fine["input"]["atol"]>coarse["input"]["atol"] or
            coarse["stop"]!=fine["stop"]):
        raise ValueError("unmatched native convergence runs")
    ref, ref_scale, ref_fov=ipole(reference_path)
    own_norm=np.linalg.norm(ref,axis=(0,1))
    native_fov=np.sqrt(scale*1e-23)*N*180/np.pi*3600*1e6
    def beam(image,fov_uas):
        sigma=20/(2*np.sqrt(2*np.log(2)))/(fov_uas/N)
        blurred=np.stack([gaussian_filter(image[:,:,i],sigma,mode="constant",cval=0)
                          for i in range(4)],axis=2)
        return {"fov_uas":float(fov_uas),"sigma_px":float(sigma),**metrics(blurred)}
    delta=np.linalg.norm(B-ref,axis=(0,1))
    return {
        "controls":CONTROLS, "source": "Prather et al. 2023 thin disk",
        "native_engine_revision":fine["engine_revision"],"ipole_revision":IPOLE,
        "raw_sha256": {label:sha(path) for label,path in
                       [("native_coarse",coarse_path),("native_fine",fine_path),("ipole",reference_path)]},
        "native_scale_Jy_per_intensity":scale,"ipole_scale_Jy_per_intensity":ref_scale,
        "coarse_settings":coarse["input"],"fine_settings":fine["input"],
        "stop_counts":dict(Counter(fine["stop"])),
        "native_coarse":metrics(A),"native_fine":metrics(B),"ipole":metrics(ref),
        "coarse_to_fine_L2_over_I":normalized_l2(A,B),
        "fine_to_ipole_L2_over_I":normalized_l2(B,ref),
        "fine_to_ipole_L2_over_own_Stokes":[float(d/n) if n else None for d,n in zip(delta,own_norm)],
        "fine_to_ipole_NMSE_eq19_ipole_denominator":[float((d/n)**2) if n else None for d,n in zip(delta,own_norm)],
        "gaussian_20uas_zero_boundary":{"native":beam(B,native_fov),"ipole":beam(ref,ref_fov)},
        "limits":"Static GRITE vs normal-observer ipole camera; independent CGS constants; no arbitrary rescaling or orientation fit. Raw metrics separate from explicitly zero-boundary Gaussian. No observation or SANE agreement claimed.",
    }


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("coarse");p.add_argument("fine");p.add_argument("reference")
    args=p.parse_args()
    print(json.dumps(compare(args.coarse,args.fine,args.reference),indent=2))
