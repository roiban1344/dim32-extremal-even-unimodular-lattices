"""Run an existing descent driver with the experimental frame operations enabled."""
import os
import runpy
import sys


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in ("drive.py", "dworker.py"):
        sys.exit("worker.py {drive.py|dworker.py} ARGS ...")
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = "1"
    import fast_frames
    fast_frames.install()
    del sys.argv[0]
    runpy.run_path(str(fast_frames.DRIVER / sys.argv[0]), run_name="__main__")


if __name__ == "__main__":
    main()
