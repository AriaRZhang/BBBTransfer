import argparse
import csv
import pandas as pd
from .core import BBBTransfer

def main():
    p=argparse.ArgumentParser(description="Score normalized mouse expression, genes in rows")
    p.add_argument("matrix",help="CSV with gene identifiers in column 1")
    p.add_argument("--out",required=True)
    p.add_argument("--ids",choices=['symbol','ensembl'],default='symbol')
    p.add_argument("--min-coverage",type=float,default=0.)
    a=p.parse_args()
    with open(a.matrix,encoding="utf-8-sig",newline="") as f:
        header=[x.strip() for x in next(csv.reader(f))[1:]]
    if len(set(header))!=len(header) or '' in header:
        p.error("Missing or duplicate sample labels")
    data=pd.read_csv(a.matrix,index_col=0,float_precision="round_trip")
    result=BBBTransfer().analyse(data,a.ids,a.min_coverage)
    result.save(a.out)
    print(result.coverage.to_string(index=False))

if __name__=='__main__':
    main()
