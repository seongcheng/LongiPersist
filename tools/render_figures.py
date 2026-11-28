"""Render one figure using the separate data release."""
from pathlib import Path
import runpy,sys
source=Path(__file__).resolve().parents[1]/'src/plotting'
sys.path.insert(0,str(source))
runpy.run_path(str(source/'render.py'),run_name='__main__')
