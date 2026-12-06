"""Run the independent checks in fresh, site-isolated Python interpreters."""
import os
import resource
import subprocess
import sys
import time
from pathlib import Path
BASE=Path(__file__).resolve().parent
def main():
    if not __debug__ or sys.version_info<(3,10):
        raise SystemExit('Use Python 3.10 or newer with assertions enabled.')
    checks=['verify.py','check_boundaries.py','bounds/check.py','bounds/completeness.py','certificates/check.py',
            'certificates/check_interfaces.py','interfaces/check_new.py','interfaces/pure_seeds.py','extra.py','fourcut.py']
    peak=0
    for path in checks:
        print('\nChecking',path,flush=True)
        t=time.monotonic()
        # -S prevents site packages from being available to the check.
        proc=subprocess.Popen([sys.executable,'-B','-S',path],cwd=BASE,env={k:v for k,v in os.environ.items() if not k.startswith('PYTHON')})
        _,status,usage=os.wait4(proc.pid,0);proc.returncode=os.waitstatus_to_exitcode(status)
        rss=int(usage.ru_maxrss*(1 if sys.platform=='darwin' else 1024));peak=max(peak,rss)
        print('exit',proc.returncode,'peak_rss_bytes',rss,'seconds',round(time.monotonic()-t,2),flush=True)
        if proc.returncode or rss>=1500000000:raise SystemExit(1)
    print('\nAll checks passed. Largest child peak RSS in bytes:',peak)
if __name__=='__main__':main()
