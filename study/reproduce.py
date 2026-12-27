"""Run from any folder after installing the wheel and pinned dependencies."""
import subprocess,sys
from pathlib import Path
p=Path(__file__).resolve().parent
if sys.flags.optimize:
    raise RuntimeError("Do not disable validation assertions with -O")
for step in ('run.py','age.py','validate.py','sensitivity.py','matched.py','figures.py','fig2.py','fig4.py'):
    subprocess.run([sys.executable,str(p/step)],check=True,cwd=p)
print("All analyses and figures complete")
