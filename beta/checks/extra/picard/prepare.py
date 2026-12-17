import csv,json,glob,re,hashlib,collections,os,itertools,math,time
from pathlib import Path
from chow import invariants
R=Path(__file__).resolve().parent
rows=lambda f: (json.loads(l) for l in open(f))
if not __debug__:raise RuntimeError('Enable Python assertions')
