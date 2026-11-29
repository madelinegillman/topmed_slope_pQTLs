#!/usr/bin/env python3
import sys
import pandas as pd

path = sys.argv[1]
thresh = float(sys.argv[2]) if len(sys.argv) > 2 else 5e-8

p = pd.read_parquet(path, columns=["pval_nominal"])["pval_nominal"]
sys.exit(0 if (p < thresh).any() else 10)