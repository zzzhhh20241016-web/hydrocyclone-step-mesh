"""Write a face and ring inventory even for non-Q9 geometries."""
from pathlib import Path
import sys
from cad import read
file,out=map(Path,sys.argv[1:])
out.mkdir(parents=True,exist_ok=False)
print(read(file,out)[1])
