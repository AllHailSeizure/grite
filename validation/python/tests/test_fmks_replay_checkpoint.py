"""Process-level and adversarial controls for the research checkpoint journal."""
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[2] / "tools"))
from fmks_replay_checkpoint import COUNTS, NUMBERS, CONTROLS, Journal, file_sha, publish


TASKS=[(0,0),(0,1),(1,0)]
PAIRS=[(1e-8,8.,1e-6,8.),(5e-9,4.,1e-7,4.)]
MANIFEST={"schema":1,"snapshot":"test","controls":[list(x) for x in PAIRS]}


def ray(index):
    results=[]
    for control in PAIRS:
        q=dict.fromkeys(COUNTS,1)
        q.update(dict.fromkeys(NUMBERS,.25))
        q.update(zip(CONTROLS,control))
        q["stop"]="capture"
        q["source"]=float(index+1)
        results.append(q)
    row,col=TASKS[index]
    return dict(row=row,col=col,results=results)


def journal(path, manifest=MANIFEST):
    return Journal(path,manifest,TASKS,PAIRS)


def test_new_resume_and_reject_partial(tmp_path):
    root=tmp_path/"journal"
    with journal(root).open(resume=False) as j:
        j.append(ray(0))
        for bad in (dict(row=0,col=1,results=[]),
                    dict(row=0,col=1,results=[{"error":"rejected"}]*2),
                    ray(2)):
            with pytest.raises(ValueError):
                j.append(bad)
        changed=ray(1)
        changed["results"][1]["root_tol"]=.25
        with pytest.raises(ValueError,match="controls"):
            j.append(changed)
        changed=ray(1)
        changed["results"][0]["tau"]=-1.
        with pytest.raises(ValueError,match="numeric"):
            j.append(changed)
    original=file_sha(root/"ray-000000.json")
    with journal(root).open(resume=True) as j:
        assert j.rays==[ray(0)]
        j.append(ray(1))
        j.append(ray(2))
        assert j.rays==[ray(i) for i in range(3)]
    assert original==file_sha(root/"ray-000000.json")
    with journal(root).open(resume=True) as j:
        assert len(j.rays)==3
        with pytest.raises(ValueError,match="complete"):
            j.append(ray(2))


@pytest.mark.parametrize("fault",["manifest","tamper","gap","foreign","unknown"])
def test_reject_corruption(tmp_path,fault):
    root=tmp_path/"journal"
    with journal(root).open(resume=False) as j:
        j.append(ray(0))
        j.append(ray(1))
    manifest=MANIFEST
    first=root/"ray-000000.json"
    if fault=="manifest":
        manifest=dict(MANIFEST,snapshot="other")
    elif fault=="tamper":
        first.write_bytes(first.read_bytes().replace(b'"source":1.0',b'"source":9.0'))
    elif fault=="gap":
        first.unlink()
    elif fault=="foreign":
        first.unlink()
        publish(first,{"manifest":"other","index":0,"ray":ray(0)})
    else:
        (root/"unexpected.json").write_text("{}")
    with pytest.raises(ValueError):
        with journal(root,manifest).open(resume=True):
            pytest.fail("corrupt journal reopened")


@pytest.mark.parametrize("after_link",[False,True])
def test_kill_during_publish_and_restore(tmp_path,after_link):
    root=tmp_path/"journal"
    # Real subprocess is stopped between file fsync and commit (or after
    # successful hard-link publication but before removal of staging alias).
    code=r"""
import importlib.util,os,sys,time
from pathlib import Path
spec=importlib.util.spec_from_file_location("checkpoint_test",sys.argv[1])
t=importlib.util.module_from_spec(spec);spec.loader.exec_module(t)
from fmks_replay_checkpoint import Journal
root=Path(sys.argv[2]); after=sys.argv[3]=="True"
with t.journal(root).open(resume=False) as j:
    j.append(t.ray(0))
    original=os.link
    def stop_at_link(src,dst):
        if after:
            original(src,dst)
        print("INTERRUPT",flush=True)
        time.sleep(30)
    os.link=stop_at_link
    j.append(t.ray(1))
"""
    p=subprocess.Popen([sys.executable,"-u","-c",code,str(Path(__file__).resolve()),
                        str(root),str(after_link)],stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE,text=True)
    try:
        # Subprocess won't block indefinitely on an unexpected failure.
        import threading
        lines=[]
        reader=threading.Thread(target=lambda:lines.append(p.stdout.readline()),daemon=True)
        reader.start()
        reader.join(10)
        assert lines==["INTERRUPT\n"]
        with pytest.raises(OSError):
            with journal(root).open(resume=True):
                pytest.fail("two writers admitted")
    finally:
        p.kill()
        p.communicate(timeout=10)
    committed=2 if after_link else 1
    before={p.name:file_sha(p) for p in root.glob("ray-*.json")}
    assert len(before)==committed
    saved=tmp_path/"fresh"
    shutil.copytree(root,saved)
    assert (saved/"ray-000001.json.pending").exists()
    with journal(saved).open(resume=True) as j:
        assert j.rays==[ray(i) for i in range(committed)]
        for i in range(committed,len(TASKS)):
            j.append(ray(i))
        assert j.rays==[ray(i) for i in range(len(TASKS))]
    assert not list(saved.glob("*.pending"))
    assert {name:file_sha(saved/name) for name in before}==before
    direct=tmp_path/"uninterrupted"
    with journal(direct).open(resume=False) as j:
        for i in range(len(TASKS)):
            j.append(ray(i))
    assert [file_sha(saved/f"ray-{i:06d}.json") for i in range(len(TASKS))]==[
        file_sha(direct/f"ray-{i:06d}.json") for i in range(len(TASKS))]
