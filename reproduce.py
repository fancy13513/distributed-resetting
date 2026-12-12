"""Run the evidence pipeline locally. Pass --paper to also build both PDFs."""
import argparse
from pathlib import Path
import subprocess,sys
root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--paper',action='store_true')
args=parser.parse_args()
for script in ['inverse','verify_designs','certify','simulate','figures']:
    subprocess.run([sys.executable, f'src/{script}.py'],cwd=root,check=True)
subprocess.run([sys.executable,'-m','unittest','discover','-s','tests','-v'],cwd=root,check=True)
if args.paper:
    subprocess.run([sys.executable,'paper/build.py','zh','en'],cwd=root,check=True)
