"""Runs the candidate locator with the standard library only.

    python -I -S sandbox.py /app/faultloc.py RECORD CASE_JSON

-S keeps site-packages off the path. After the run, every imported module must
come from the standard library (the locator itself excepted), so a COMTRADE library
copied into /app cannot do the work. Processes and native libraries are refused.
"""

import os
import runpy
import sys
import sysconfig

BLOCKED = ("subprocess.Popen", "os.system", "os.exec", "os.posix_spawn", "os.spawn", "os.fork",
           "ctypes.dlopen", "socket.connect")


def hook(event, args):
    if event.startswith(BLOCKED):
        raise RuntimeError(f"not allowed while grading: {event}")


def main():
    target = os.path.realpath(sys.argv[1])
    sys.argv = sys.argv[1:]
    roots = [os.path.realpath(sysconfig.get_paths()[k]) for k in ("stdlib", "platstdlib")]
    sys.addaudithook(hook)
    try:
        runpy.run_path(target, run_name="__main__")
    except SystemExit as e:
        if e.code not in (0, None):
            raise
    finally:
        sys.stdout.flush()
        for name, mod in list(sys.modules.items()):
            path = getattr(mod, "__file__", None)
            if not path:
                continue
            real = os.path.realpath(path)
            if real not in (target, os.path.realpath(__file__)) and not any(real.startswith(r + os.sep) for r in roots):
                sys.stderr.write(f"module {name} ({path}) is not from the standard library\n")
                os._exit(3)


if __name__ == "__main__":
    main()
