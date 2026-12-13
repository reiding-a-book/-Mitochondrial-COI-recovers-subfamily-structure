import os
HERE=os.path.dirname(os.path.abspath(__file__))
OUT=os.path.join(HERE,'..','misc'); os.makedirs(OUT,exist_ok=True)
U=os.path.join(HERE,'..','..','Gene_data')+'/'   # Downloads/Gene_data
import itertools, statistics
def readfa(p):
    d={};n=None
    for l in open(p):
        l=l.strip()
        if l.startswith('>'): n=l[1:].split()[0]; d[n]=''
        elif n: d[n]+=l.upper()
    return d
aln=readfa(U+'Data/aligned_Loricariidae.fasta')
names=list(aln); L=len(aln[names[0]])
print('len',L, set(len(s) for s in aln.values()))
# p-distance
def pd(a,b):
    c=d=0
    for x,y in zip(a,b):
        if x in 'ACGT' and y in 'ACGT':
            c+=1; d+= x!=y
    return d/c if c else float('nan'), c
sub={}
import openpyxl
for f in ['Base/targets_Loricariidae.xlsx','Base/outgroup.xlsx']:
    ws=openpyxl.load_workbook(U+f).active
    for r in list(ws.iter_rows(values_only=True))[1:]: sub[r[0].replace(' ','_')]=r[2]
P={}
for a,b in itertools.combinations(names,2):
    P[(a,b)]=P[(b,a)]=pd(aln[a],aln[b])[0]
sp=lambda n:n.split('|')[0]
groups={}
for n in names: groups.setdefault(sub[sp(n)],[]).append(n)
print({g:len(v) for g,v in groups.items()})
for g1,g2 in itertools.combinations_with_replacement(sorted(groups),2):
    vals=[P[(a,b)] for a in groups[g1] for b in groups[g2] if a!=b]
    if vals: print(f'{g1:18s} {g2:18s} mean {statistics.mean(vals)*100:.1f}% range {min(vals)*100:.1f}-{max(vals)*100:.1f} n={len(vals)}')
# congeneric
gen={}
for n in names: gen.setdefault(sp(n).split('_')[0],[]).append(n)
for g,v in gen.items():
    if len(v)>1:
        vals=[P[(a,b)] for a,b in itertools.combinations(v,2)]
        print('genus',g,f'{statistics.mean(vals)*100:.2f}% {min(vals)*100:.2f}-{max(vals)*100:.2f}')
low=sorted((P[(a,b)],sp(a),sp(b)) for a,b in itertools.combinations(names,2))[:12]
for x in low: print(f'{x[0]*100:.2f}% {x[1]} {x[2]}')
high=sorted((P[(a,b)],sp(a),sp(b)) for a,b in itertools.combinations(names,2))[-5:]
for x in high: print(f'HIGH {x[0]*100:.2f}% {x[1]} {x[2]}')
# translation check, vertebrate mito
import re
code={}
bases='TCAG'
aa='FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG'
i=0
for a in bases:
  for b in bases:
    for c in bases: code[a+b+c]=aa[i]; i+=1
raw=readfa(U+'Data/all_raw.fasta')
for n,s in raw.items():
    best=None
    for f in range(3):
        prot=''.join(code.get(s[i:i+3],'X') for i in range(f,len(s)-2,3))
        st=prot.count('*')
        if best is None or st<best[0]: best=(st,f)
    if best[0]>0: print('STOP',n,best)
# columns
var=sum(1 for i in range(L) if len(set(aln[n][i] for n in names)-set('-N?'))>1)
gapcols=sum(1 for i in range(L) if any(aln[n][i]=='-' for n in names))
print('variable',var,'gapcols',gapcols)
# gc
for n in names[:0]: pass
gc=[ (s.count('G')+s.count('C'))/max(1,sum(s.count(x) for x in 'ACGT')) for s in raw.values()]
print('GC mean %.1f range %.1f-%.1f'%(statistics.mean(gc)*100,min(gc)*100,max(gc)*100))
# (the full p-distance matrix is written by run_all.sh to Gene_data/Data/pdistance_matrix.xlsx)
