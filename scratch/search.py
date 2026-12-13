import os
import sys
for key in ('VECLIB_MAXIMUM_THREADS','RSI_CHECK_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','RAYON_NUM_THREADS'):
    os.environ[key]='1'
sys.dont_write_bytecode=True
sys.path.insert(0,os.environ['CHECK_DIR'])
import check
import itertools as it
import numpy as np
import scipy.sparse as sp
import cvxpy as cp
from collections import defaultdict
import time
import pickle

start=time.time()
def log(*args):
    print(round(time.time()-start,3),*args,flush=True)

reynolds=float(sys.argv[1])
counts=list(map(int,sys.argv[2]))
labels=[(harm,branch) for harm,count in enumerate(counts) for branch in range(count)]
cache=f'scratch/{reynolds}-{sys.argv[2]}.pkl'
if os.path.exists(cache) and os.path.getsize(cache):
    model=pickle.load(open(cache,'rb'))
else:
    model=check.System(reynolds,1.659,labels,log)
    del model.g
    pickle.dump(model,open(cache,'wb'))
size=model.m
qvar=size
scale=0.1
eps=1e-6/scale**2
parity=[mode.n%2+2*(mode.eps<0) for mode in model.modes]+[4]
def char(term):
    result=0
    for index in term:
        result^=parity[index]
    return result

def terms(low,high):
    return [term for degree in range(low,high+1) for term in it.combinations_with_replacement(range(size+1),degree)]

def prod(*args):
    return tuple(sorted(sum(args,())))

def matrix(rows,cols,entries):
    rid,cid,val=zip(*entries)
    return sp.coo_matrix((val,(rid,cid)),shape=(rows,cols)).tocsc()

def coeffmap(basis,columns):
    return matrix(len(basis),len(columns),[(basis[term],idx,val) for idx,col in enumerate(columns) for term,val in col.items()])

def groups(basis):
    result=defaultdict(list)
    for term in basis:
        result[char(term)].append(term)
    return result

def invariant(term):
    waves=[model.modes[index].n for index in term if index!=size]
    return not char(term) and 2*max(waves,default=0)==sum(waves)

active_counts=list(map(int,os.getenv('ACTIVE',sys.argv[2])))
active=[index for index,mode in enumerate(model.modes) if mode.n<len(active_counts) and sum(prev.n==mode.n for prev in model.modes[:index])<(2 if mode.n else 1)*active_counts[mode.n]]
passive=sorted(set(range(size))-set(active))
energy_terms=[(size,size)]+[(index,size,size) for index in active if not model.modes[index].n and not parity[index]]
pbasis=sorted([term for term in terms(2,3) if invariant(term) and all(index in active for index in term)]+[prod(term[:-2],(index,index)) for index in passive+[size] for term in energy_terms],key=lambda term:(len(term),term))
target={term:idx for idx,term in enumerate(filter(lambda term:not char(term),terms(2,4)))}
grambasis=groups(terms(1,2))
affine=terms(0,1)
ssbasis=[term for term in terms(0,2) if not char(term)]
drift=[]
for index in range(size):
    row=defaultdict(float)
    for other in range(size):
        row[other,]+=model.Lmat[index,other]
        for mid in range(size):
            row[prod((mid,),(other,))]+=scale*model.N[index,mid,other]
    drift.append({key:val for key,val in row.items() if val})

def derive(term):
    output=defaultdict(float)
    for pos,index in enumerate(term):
        if index==size:
            output[term]-=model.kappa
        else:
            for fac,val in drift[index].items():
                output[prod(term[:pos]+term[pos+1:],fac)]-=val
    return output

def mismatch(term,index):
    output=defaultdict(float)
    if index in term:
        rest=list(term)
        rest.remove(index)
        output[tuple(rest)]+=term.count(index)
    if qvar in term:
        output[prod(term[:-2],(index,))]-=2
    return output

def gpoly(index):
    output=defaultdict(float)
    for left,right in zip(*np.nonzero(model.G[index])):
        term=prod(affine[left],affine[right])
        output[term+(size,size)]+=model.G[index][left,right]*scale**len(term)
    return output

def grammap(rows,cols,offset=()):
    return matrix(len(rows),len(cols)**2,[(rows[prod(left,right,offset)],num,1.) for num,(left,right) in enumerate(it.product(cols,repeat=2))])

fixed=np.zeros(len(target))
for index,rate in enumerate([*model.lam,model.kappa]):
    fixed[target[index,index]]-=eps/2
    for other in range(size+1):
        fixed[target[prod((index,index),(other,other))]]-=rate

params=cp.Variable(len(pbasis))
mu=cp.Variable(size)
slack=cp.Variable()
constraints=[slack<=0.01]
if 'MINMU' in os.environ:
    constraints.append(mu[active]>=float(os.environ['MINMU']))
for index in passive:
    for term in pbasis:
        if size in term:
            constraints.append(params[pbasis.index(prod(term[:-2],(index,index))) ]==params[pbasis.index(term)])
if passive:
    constraints.extend([mu[passive]==0])
rhs=fixed+coeffmap(target,list(map(derive,pbasis)))@params-coeffmap(target,list(map(gpoly,range(size))))@mu/2
svars=cp.Variable((len(ssbasis),size))
if passive:
    constraints.append(svars[:,passive]==0)
rhs-=coeffmap(target,[{term+(size,size):1} for term in ssbasis])@svars@(scale*np.array(model.C))
blocks={}
for code,basis in grambasis.items():
    dim=len(basis)
    gram=cp.Variable((dim,dim),symmetric=True)
    blocks[code]=gram
    rhs-=grammap(target,basis)@cp.vec(gram,order='C')
    subset=[index for index in active if parity[index]==code]
    shifted=gram-slack*np.eye(dim)
    if subset:
        cross=cp.hstack([cp.reshape(coeffmap({term:num for num,term in enumerate(basis)},[mismatch(term,index) for term in pbasis])@params,(dim,1),order='C') for index in subset])
        shifted=cp.bmat([[shifted,cross],[cross.T,2*cp.diag(mu[subset])]])
    constraints.append(shifted>>0)
constraints.append(rhs==0)
for index in active:
    bundle=defaultdict(list)
    for term in affine:
        bundle[min(char(term),char(term)^parity[index])].append(term)
    for basis in bundle.values():
        pairs=list(it.product(basis,repeat=2))
        smap=matrix(len(pairs),len(ssbasis),[(num,ssbasis.index(prod(left,right)),1 if left==right else .5) for num,(left,right) in enumerate(pairs) if not char(left+right)])
        mm=[mismatch(term,index) for term in pbasis]
        entries=[(num,col,pol[prod(left,right)]*(1 if left==right else .5)) for num,(left,right) in enumerate(pairs) for col,pol in enumerate(mm) if prod(left,right) in pol]
        base=smap@svars[:,index]
        for sign in ([1,-1] if entries and not parity[index] else [1]):
            expr=base+sign*matrix(len(pairs),len(pbasis),entries)@params if entries else base
            constraints.append(cp.reshape(expr,(len(basis),len(basis)),order='C')>>slack*np.eye(len(basis)))
problem=cp.Problem(cp.Maximize(slack),constraints)
log('setup',len(pbasis),len(target),[len(group) for group in grambasis.values()])
if 'EXPORT' in os.environ:
    from export import export
    export(globals())
    sys.exit()
elif 'SCS' in os.environ:
    problem.solve(solver='SCS',scale=float(os.getenv('SCALING','0.1')),eps=float(os.getenv('TOL','2e-6')),max_iters=int(os.getenv('ITERS','5000')),verbose=True)
else:
    problem.solve(solver='CLARABEL',max_threads=2,verbose=True,max_iter=40)
log(problem.status,slack.value,mu.value)
if params.value is not None:
    pickle.dump((pbasis,params.value,ssbasis,svars.value,mu.value,grambasis,{key:var.value for key,var in blocks.items()}),open(cache+'.out','wb'))
