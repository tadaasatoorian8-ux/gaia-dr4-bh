"""SHA-256 manifest of the raw DR4 epoch files + pinned environment snapshot.

  python make_manifest.py pilot samples            # writes <dir>/epoch_checksums.sha256 and <dir>/env_snapshot.txt for each dir
  python make_manifest.py data --verify            # re-hash and compare with <dir>/epoch_checksums.sha256 (exit 1 on any mismatch/missing/extra file)

Raw epoch files = every  <dir>/epoch/*.csv  (DataLink downloads, astro_*.csv / rv_*.csv) and every  <dir>/*EPOCH*.csv|vot  (hand-downloaded samples).
checksums use the 'sha256sum' format ("<hash>  <relative path>") so  sha256sum -c epoch_checksums.sha256  also works.
env_snapshot.txt: git SHA (+ dirty flag), python, platform, CPU count, torch / CUDA / device / arch list, pip freeze, and SHA-256 of every code file."""
import sys, os, glob, hashlib, platform, subprocess, argparse, datetime

HERE = os.path.dirname(os.path.abspath(__file__))

def sha256(path, buf=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(buf), b""): h.update(b)
    return h.hexdigest()

def raw_files(d):
    fs = set(glob.glob(os.path.join(d, "epoch", "*.csv")))
    for ext in ("csv", "vot"): fs |= set(glob.glob(os.path.join(d, f"*EPOCH*.{ext}")))
    return sorted(fs)

def write_checksums(d):
    fs = raw_files(d); out = os.path.join(d, "epoch_checksums.sha256")
    with open(out, "w", newline="\n") as f:
        for p in fs: f.write(f"{sha256(p)}  {os.path.relpath(p, d).replace(os.sep, '/')}\n")
    print(f"{out}: {len(fs)} files, {sum(os.path.getsize(p) for p in fs)/1e6:.1f} MB"); return len(fs)

def verify(d):
    man = os.path.join(d, "epoch_checksums.sha256"); want = {}
    for line in open(man): h, p = line.rstrip("\n").split("  ", 1); want[p] = h
    have = {os.path.relpath(p, d).replace(os.sep, "/"): p for p in raw_files(d)}; bad = 0
    for p, h in want.items():
        if p not in have: print("MISSING", p); bad += 1
        elif sha256(have[p]) != h: print("MISMATCH", p); bad += 1
    for p in have:
        if p not in want: print("EXTRA (not in manifest)", p); bad += 1
    print(f"{d}: {len(want)} listed, {bad} problems"); return bad

def run(cmd):
    try: return subprocess.run(cmd, capture_output=True, text=True, cwd=HERE, timeout=120).stdout.strip()
    except Exception as ex: return f"<unavailable: {ex}>"

def env_snapshot(d):
    L = [f"snapshot_time_local   {datetime.datetime.now().astimezone().isoformat(timespec='seconds')}",
         f"git_sha              {run(['git', 'rev-parse', 'HEAD'])}", f"git_branch           {run(['git', 'rev-parse', '--abbrev-ref', 'HEAD'])}",
         f"git_dirty_files      {len([l for l in run(['git', 'status', '--porcelain']).splitlines() if l.strip()])}",
         f"python               {sys.version.split()[0]}  ({sys.executable})", f"platform             {platform.platform()}  {platform.machine()}",
         f"cpu_count_logical    {os.cpu_count()}"]
    try:
        import torch
        L += [f"torch                {torch.__version__}", f"torch_cuda_build     {torch.version.cuda}", f"cuda_available       {torch.cuda.is_available()}"]
        if torch.cuda.is_available():
            L += [f"cuda_device          {torch.cuda.get_device_name(0)}  capability={torch.cuda.get_device_capability(0)}", f"cuda_arch_list       {torch.cuda.get_arch_list()}"]
        else: L.append("cuda_device          none (CPU run)")
    except Exception as ex: L.append(f"torch                <unavailable: {ex}>")
    L += ["", "# SHA-256 of code files (so a rerun can prove it used identical code)"]
    for p in sorted(glob.glob(os.path.join(HERE, "*.py")) + glob.glob(os.path.join(HERE, "*.ps1")) + glob.glob(os.path.join(HERE, "requirements.txt")) + glob.glob(os.path.join(HERE, "crowd_calibration.csv"))):
        L.append(f"{sha256(p)}  {os.path.basename(p)}")
    L += ["", "# pip freeze", run([sys.executable, "-m", "pip", "freeze"])]
    out = os.path.join(d, "env_snapshot.txt"); open(out, "w", newline="\n").write("\n".join(L) + "\n"); print(f"{out}: written")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("dirs", nargs="+"); ap.add_argument("--verify", action="store_true"); o = ap.parse_args(); bad = 0
    for d in o.dirs:
        if o.verify: bad += verify(d)
        else: write_checksums(d); env_snapshot(d)
    sys.exit(1 if bad else 0)
