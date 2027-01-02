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


@pytest.mark.parametrize("flags",[("--full128",),
    ("--full128","--checkpoint-dir","journal"),
    ("--full128","--limit-rays","1"),
    ("--full16","--full128","--checkpoint-dir","journal","--limit-rays","1")])
def test_full128_requires_explicit_bounded_checkpoint(tmp_path,monkeypatch,flags):
    import replay_fmks_adaptive_rays as replay
    # A nonexistent input proves argument rejection occurs before any snapshot read.
    monkeypatch.setattr(sys,"argv",["replay",str(tmp_path/"absent"),str(tmp_path/"report"),*flags])
    with pytest.raises(SystemExit) as exc:
        replay.main()
    assert exc.value.code==2


def test_full128_manifest_and_bounded_resume(tmp_path,monkeypatch):
    import json
    import numpy as np
    from types import SimpleNamespace
    import replay_fmks_adaptive_rays as replay
    from fmks_replay_checkpoint import read_sealed

    # Exercise the actual CLI orchestration, camera grid, manifest, journal,
    # and bounded resume with ONLY manufactured ray results. No M87 bytes,
    # native transfer call, observational likelihood or physical validation.
    snapshot=tmp_path/"synthetic.h5"
    snapshot.write_bytes(b"test-only snapshot identity")
    fake_native=tmp_path/"test-native.bin"
    fake_native.write_bytes(b"test-only native identity")
    dump=SimpleNamespace(coords=SimpleNamespace(a=.9375),primitives=np.ones(1))
    monkeypatch.setattr(replay,"SHA256",file_sha(snapshot))
    monkeypatch.setattr(replay,"native_module",lambda:SimpleNamespace(
        __file__=str(fake_native),_diagnostic_adaptive_ray=None))
    monkeypatch.setattr(replay,"read_dump",lambda path:dump)
    monkeypatch.setattr(replay,"GrmhdPlasma",lambda *a,**kw:None)
    monkeypatch.setattr(replay,"GrmhdMedium",lambda *a,**kw:None)
    monkeypatch.setattr(replay,"native_medium",lambda medium:None)
    monkeypatch.setattr(replay,"version",lambda name:"test-only-"+name)
    calls=[]
    def fake_run(task):
        _,_,_,_,xs,ys,controls,_=replay.WORK
        assert xs.shape==ys.shape==(128,128)
        assert controls==replay.COARSE_FINE==tuple(PAIRS)
        calls.append(task)
        value=ray(0)
        value.update(row=task[0],col=task[1])
        return value
    monkeypatch.setattr(replay,"run",fake_run)
    output=tmp_path/"report.json"
    root=tmp_path/"journal"
    def invoke(directory,limit,resume=False):
        args=["replay",str(snapshot),str(output),"--full128","--checkpoint-dir",str(directory),"--limit-rays",str(limit)]
        if resume:
            args.append("--resume")
        monkeypatch.setattr(sys,"argv",args)
        with pytest.raises(SystemExit) as exc:
            replay.main()
        assert exc.value.code==4
        result=json.loads(output.read_text())
        assert result["n"]==128 and result["complete"] is False
        assert "source_L1_relative" not in result and "tau_L1_relative" not in result
        return result
    first=invoke(root,2)
    assert first["committed_count"]==2 and calls==[(0,0),(0,1)]
    identity=read_sealed(root/"manifest.json")
    assert identity["n"]==128
    assert identity["tasks"]==[[i,j] for i in range(128) for j in range(128)]
    assert identity["controls"]==[list(c) for c in PAIRS]
    assert identity["snapshot_sha"]==file_sha(snapshot)
    assert identity["native_sha"]==file_sha(fake_native)
    previous={p.name:file_sha(p) for p in root.glob("ray-*.json")}
    saved=tmp_path/"fresh"
    shutil.copytree(root,saved)
    result=invoke(saved,127,True)
    assert result["committed_count"]==129
    assert calls==[(i//128,i%128) for i in range(129)]
    assert [(r["row"],r["col"]) for r in result["rays"]]==calls
    assert all(len(r["results"])==2 for r in result["rays"])
    assert {name:file_sha(saved/name) for name in previous}==previous
    # Identity binding rejects accidentally resuming this grid as full16.
    monkeypatch.setattr(sys,"argv",["replay",str(snapshot),str(output),"--full16","--checkpoint-dir",str(saved),"--resume","--limit-rays","1"])
    with pytest.raises(ValueError,match="manifest mismatch"):
        replay.main()
    assert len(calls)==129


def test_checkpoint_parallel_rejection_bounds_work_and_preserves_prefix(tmp_path,monkeypatch):
    """Thread pool substitutes only execution transport, not CLI or journal."""
    import json
    import numpy as np
    import threading
    from concurrent.futures import ThreadPoolExecutor
    from types import SimpleNamespace
    import replay_fmks_adaptive_rays as replay

    snapshot=tmp_path/"synthetic.h5"
    snapshot.write_bytes(b"test-only snapshot identity")
    fake_native=tmp_path/"test-native.bin"
    fake_native.write_bytes(b"test-only native identity")
    dump=SimpleNamespace(coords=SimpleNamespace(a=.9375),primitives=np.ones(1))
    monkeypatch.setattr(replay,"SHA256",file_sha(snapshot))
    monkeypatch.setattr(replay,"native_module",lambda:SimpleNamespace(
        __file__=str(fake_native),_diagnostic_adaptive_ray=None))
    monkeypatch.setattr(replay,"read_dump",lambda path:dump)
    monkeypatch.setattr(replay,"GrmhdPlasma",lambda *a,**kw:None)
    monkeypatch.setattr(replay,"GrmhdMedium",lambda *a,**kw:None)
    monkeypatch.setattr(replay,"native_medium",lambda medium:None)
    monkeypatch.setattr(replay,"version",lambda name:"test-only-"+name)
    monkeypatch.setattr(replay.multiprocessing,"get_context",lambda name:None)
    monkeypatch.setattr(replay,"ProcessPoolExecutor",
                        lambda max_workers,mp_context:ThreadPoolExecutor(max_workers=max_workers))
    calls=[]
    lock=threading.Lock()
    reject=True

    def fake_run(task):
        with lock:
            calls.append(task)
        if reject and task==(0,1):
            return dict(row=0,col=1,results=[{"error":"manufactured rejection"}]*2)
        value=ray(0)
        value.update(row=task[0],col=task[1])
        return value

    monkeypatch.setattr(replay,"run",fake_run)
    report=tmp_path/"report.json"
    root=tmp_path/"journal"
    args=["replay",str(snapshot),str(report),"--full128","--checkpoint-dir",
          str(root),"--limit-rays","32","--workers","2"]
    monkeypatch.setattr(sys,"argv",args)
    with pytest.raises(RuntimeError,match="checkpoint prefix retained"):
        replay.main()
    # Two in-flight submissions plus one replacement after the first commit.
    # An eager pool.map drained all 32 before returning the rejection.
    assert set(calls)<={(0,0),(0,1),(0,2)}
    assert {(0,0),(0,1)}<=set(calls)
    assert len(calls)<=3
    failed=json.loads(report.read_text())
    assert failed["complete"] is False and failed["failed_count"]==1
    assert failed["rejected_ray"]["col"]==1
    assert [(r["row"],r["col"]) for r in failed["rays"]]==[(0,0)]
    before=file_sha(root/"ray-000000.json")
    assert len(list(root.glob("ray-*.json")))==1

    reject=False
    calls.clear()
    monkeypatch.setattr(sys,"argv",[*args[:-4],"--limit-rays","3","--workers","2","--resume"])
    with pytest.raises(SystemExit) as exc:
        replay.main()
    assert exc.value.code==4
    resumed=json.loads(report.read_text())
    assert resumed["committed_count"]==4
    assert [(r["row"],r["col"]) for r in resumed["rays"]]==[(0,i) for i in range(4)]
    assert sorted(calls)==[(0,1),(0,2),(0,3)]
    assert before==file_sha(root/"ray-000000.json")


def test_ordered_worker_window_cancels_unconsumed_futures():
    from contextlib import closing
    import replay_fmks_adaptive_rays as replay

    class Future:
        def __init__(self, task):
            self.task=task
            self.cancelled=False

        def result(self):
            if self.task==1:
                raise RuntimeError("worker failed")
            return self.task

        def cancel(self):
            self.cancelled=True
            return True

    class Pool:
        def __init__(self):
            self.submitted=[]

        def submit(self, fn, task):
            result=Future(task)
            self.submitted.append(result)
            return result

    pool=Pool()
    with pytest.raises(ValueError,match="consumer rejected"):
        with closing(replay.bounded_ordered_results(pool,range(20),3)) as results:
            assert next(results)==0
            raise ValueError("consumer rejected")
    assert [f.task for f in pool.submitted]==[0,1,2]
    assert [f.cancelled for f in pool.submitted]==[False,True,True]

    pool=Pool()
    with pytest.raises(RuntimeError,match="worker failed"):
        with closing(replay.bounded_ordered_results(pool,range(20),3)) as results:
            assert next(results)==0
            next(results)
    assert [f.task for f in pool.submitted]==[0,1,2,3]
    assert [f.cancelled for f in pool.submitted]==[False,False,True,True]
