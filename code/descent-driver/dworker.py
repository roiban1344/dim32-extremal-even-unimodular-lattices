"""One descent worker (one vCPU): runs a list of tasks, each = one slice of one class's orbit enumeration followed
by the driver on those orbits. Resumable: a finished task leaves OUT/done/<task id>; an interrupted one resumes
inside drive.py (it skips rows already in its output). Storage sync (records, outputs) is the VM script's job.
Task lines (TSV): id  k  classdir  t  r  R  [est  s  S]   (k=13: t=0; k=12: t = a maximal t of that class; with S > 1,
only the rows i of the slice with i % S == s: a sub-chunk, for slices whose orbits sit in one pair of first elements)
One failing task does not stop the others: OUT/failed/<task id> (JSON: attempts, state, err) is written before a task
starts and removed when it is complete, a failed task is tried again after all the others, MAX_ATTEMPTS (3) times in
all, and then left there. A task is done only when none of its rows is unresolved (drive.py). So a stage is complete
only when every listed task has its done marker; vmsummary.py counts the rest. The VM script clears failed/ at boot.
Exit status: 0 = nothing left to try, 3 = start me again, anything else = the process itself failed.
usage: python3 dworker.py TASKS.tsv OUT WORKER
Memory: a long-lived worker's resident memory creeps up (PARI stack pages, class objects), so after MAX_TASKS
(default 4) tasks it exits with status 3 while tasks remain; the VM script restarts it in a loop."""
import numpy as np
import os
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):   # one BLAS thread per worker: many workers per VM
    os.environ.setdefault(_v, '1')

os.environ.setdefault('PARI_STACK', '3e8')
import json, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)


def note(path, **kw):
    with open(path + '.tmp', 'w') as f:
        json.dump(kw, f)
    os.replace(path + '.tmp', path)


def attempts(path):
    try:
        return json.load(open(path))['attempts']
    except Exception:
        return 0


def task(line, out):
    """run one task to its end; returns its counters (raises if the enumeration or the process fails)"""
    import drive
    tid, k, cdir, t, r, R = line.split('\t')[:6]; k, t, r, R = int(k), int(t), int(r), int(R)
    t0 = time.time(); work = os.path.join(out, 'reps', tid); os.makedirs(work, exist_ok=True)
    for f in os.listdir(cdir):                       # enumerators read their tables from the cwd
        if f.endswith('.bin') and not f.startswith('reps') and not os.path.exists(os.path.join(work, f)):
            os.symlink(os.path.abspath(os.path.join(cdir, f)), os.path.join(work, f))
    if k == 13:
        rf = os.path.join(work, 'reps_%d.bin' % r); cmd = [os.path.join(HERE, 'glueorb'), os.environ.get('GLUEORB', 'full2'), str(r), str(R)]   # full2: slice by the first two elements (balanced; plan.py assumes it)
    else:
        H = json.load(open(os.path.join(cdir, 'info.json')))['H']
        rf = os.path.join(work, 'reps_%d_%d.bin' % (t, r)); cmd = [os.path.join(HERE, 'orb12'), os.environ.get('ORB12', 'full2'), str(t), str(H), str(r), str(R)]
    if not os.path.exists(rf + '.ok'):
        p = subprocess.run(cmd, cwd=work, capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError('%s exit %d: %s' % (os.path.basename(cmd[0]), p.returncode, p.stderr.strip()[-300:]))
        open(rf + '.ok', 'w').write(p.stdout)
    cols = line.rstrip('\n').split('\t')
    if len(cols) >= 9 and int(cols[8]) > 1:         # sub-chunk s of S: only the rows i with i % S == s of the same slice
        s_, S_ = int(cols[7]), int(cols[8]); W = 15 if k == 13 else 14
        sf = rf + '.s%d_%d' % (s_, S_)
        if not os.path.exists(sf + '.ok'):
            np.fromfile(rf, dtype=np.uint16).reshape(-1, W)[s_::S_].tofile(sf); open(sf + '.ok', 'w').write('')
        rf = sf
    t1 = time.time()
    st = drive.run(k, cdir, t, os.path.join(out, tid + '.jsonl'), [rf])
    st.update(task=tid, t_enum=round(t1 - t0, 1), t_drive=round(time.time() - t1, 1))
    return st


def main(tasks, out, worker):
    for d in ('done', 'reps', 'failed'):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    os.environ.setdefault('WORKER', worker); os.environ.setdefault('RECORDS', os.path.join(out, '..', 'records'))
    ran = 0; maxt = int(os.environ.get('MAX_TASKS', '4')); maxa = int(os.environ.get('MAX_ATTEMPTS', '3'))
    todo = []
    for line in open(tasks):
        if line.strip() and not line.startswith('#'):
            tid = line.split('\t')[0]; fp = os.path.join(out, 'failed', tid)
            if not os.path.exists(os.path.join(out, 'done', tid)) and attempts(fp) < maxa:
                todo.append((attempts(fp), len(todo), tid, fp, line))
    todo.sort()                                      # fresh tasks first, in the order of the list
    for n, _, tid, fp, line in todo:
        note(fp, attempts=n + 1, state='running', at=int(time.time()))   # counts even if this process is killed
        err = None
        try:
            st = task(line, out)
            if st['unresolved']:
                err = '%d unresolved rows' % st['unresolved']
        except Exception as e:
            err = '%s: %s' % (type(e).__name__, e)
            import traceback; traceback.print_exc()
            if isinstance(e, (OSError, MemoryError)):   # not the task's fault: a fresh process, after the script's pause
                note(fp, attempts=n + 1, state='failed', err=err[:500], at=int(time.time())); raise
        if err:
            note(fp, attempts=n + 1, state='failed', err=err[:500], at=int(time.time()))
            print('task %s attempt %d failed: %s' % (tid, n + 1, err), file=sys.stderr, flush=True)
        else:
            note(os.path.join(out, 'done', tid), **st); os.remove(fp)
            print(json.dumps(st), flush=True)
        ran += 1
        if ran >= maxt:
            sys.exit(3)          # restart me (fresh memory); done markers make the restart resume after this task
    if any(attempts(fp) < maxa for _, _, tid, fp, _ in todo if os.path.exists(fp)):
        sys.exit(3)              # another round for the failed ones


if __name__ == '__main__':
    main(*sys.argv[1:4])
