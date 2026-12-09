"""Simultaneous one-sided empirical Bernstein bounds for the full-plane gap."""
import argparse
import csv
import gzip
import io
import math
from pathlib import Path

DATA=Path(__file__).resolve().parents[1]/'data'
FIELDS=('n','bin','reps','placements','lo_sum','lo_sq','hi_sum','hi_sq')
DEN=4096
FAMILY_ERROR=0.001


def read(path):
    opener=gzip.open if path.suffix=='.gz' else open
    with opener(path,'rt') as source:
        rows=csv.DictReader(source,delimiter='\t')
        assert tuple(rows.fieldnames)==FIELDS
        data={}
        for row in rows:
            n,k,reps,places,*moments=[int(row[s]) for s in FIELDS]
            assert (n,k) not in data and reps>1 and places==8
            data[n,k]=[reps,places,*moments]
        assert set(data)=={(n,k) for n in range(3,21) for k in range(1840,2256)}
        return data


def combine(paths):
    result=read(paths[0])
    for path in paths[1:]:
        more=read(path)
        for key,a in result.items():
            b=more[key]
            assert a[1]==b[1]
            a[0]+=b[0]
            for j in range(2,6):
                a[j]+=b[j]
    return result


def write_totals(path,data):
    # Deterministic gzip header for a reproducible archive.
    with path.open('wb') as target:
        with gzip.GzipFile(fileobj=target,mode='wb',filename='',mtime=0) as compressed:
            with io.TextIOWrapper(compressed,encoding='utf-8',newline='') as out:
                out.write('\t'.join(FIELDS)+'\n')
                for (n,k),a in sorted(data.items()):
                    out.write('\t'.join(map(str,[n,k,*a]))+'\n')


def summarize(data):
    log=math.log(2*(2*len(data))/FAMILY_ERROR)
    ranges={}
    for (n,k),(reps,places,ls,lq,hs,hq) in data.items():
        lower_upper=[]
        for direction,s,square in [(-1,ls,lq),(1,hs,hq)]:
            units=2*places
            variance=(reps*square-s*s)/(reps*(reps-1)*units**2)
            error=math.sqrt(2*variance*log/reps)+14*log/(3*(reps-1))
            point=s/(reps*units)+direction*(error+1e-10)
            rounded=(math.floor if direction<0 else math.ceil)(point*10**6)/10**6
            lower_upper.append(rounded)
        assert lower_upper[0]<=lower_upper[1]
        ranges[n,k]=lower_upper
    print('n\tcritical_lower\tcritical_upper\tpositive_bin_start\tpositive_bin_end_exclusive')
    for n in range(3,21):
        c=DEN//2
        lo=max(ranges[n,c][0],ranges[n,c-1][0])
        hi=min(ranges[n,c][1],ranges[n,c-1][1])
        assert lo<=hi
        left=right=c
        while (n,left-1) in ranges and ranges[n,left-1][0]>0:
            left-=1
        while (n,right) in ranges and ranges[n,right][0]>0:
            right+=1
        print(f'{n}\t{lo:.6f}\t{hi:.6f}\t'+(f'{left}\t{right}' if left<right else '-\t-'))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('inputs',nargs='*',type=Path)
    ap.add_argument('--save-totals',type=Path)
    args=ap.parse_args()
    data=combine(args.inputs or [DATA/'critical-totals.tsv'])
    if args.save_totals:
        write_totals(args.save_totals,data)
    summarize(data)
