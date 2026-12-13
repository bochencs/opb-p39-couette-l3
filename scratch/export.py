import json
from fractions import Fraction
from pathlib import Path

def export(context):
    globals().update(context)
    pterms,pvalues,sterms,svalues,mus,bases,grams=pickle.load(open(cache+'.out','rb'))
    if pterms!=pbasis or sterms!=ssbasis or bases!=grambasis:
        raise ValueError('Cached search and requested mode partitions differ')
    floor=float(os.getenv('FLOOR','1e-7'))
    offset=float(os.getenv('OFFSET','0'))
    young=[f'{max((val+offset)*scale**2,floor):.12f}' if index in active else '0.000000001' for index,val in enumerate(mus)]
    mus=np.array(list(map(float,young)))/scale**2
    def exponent(term):
        return [term.count(index) for index in range(size+1)]
    def poly(values,power):
        return [[val*scale**(power-len(term)),exponent(term)] for term,val in values.items() if val]
    def block(basis,gram,power):
        diag=np.array([scale**(power/2-len(term)) for term in basis])
        real=gram*np.outer(diag,diag)
        return dict(basis=list(map(exponent,basis)),gram=real[np.triu_indices(len(basis))].tolist())
    def quadratic(values):
        gram=np.array([[values.get(prod(left,right),0.)*(1 if left==right else .5) for right in affine] for left in affine])
        if np.linalg.eigvalsh(gram)[0]<=0:
            log('bad quadratic',np.linalg.eigvalsh(gram)[0])
        return [block(affine,gram,2 if values is vq else 3)]
    perturb=dict(zip(pterms,pvalues))
    for index in passive:
        for term in pterms:
            if size in term:
                perturb[prod(term[:-2],(index,index))]=perturb[term]
    vq={(index,index):.5 for index in range(size+1)}
    vq.update({term[:-2]:val for term,val in perturb.items() if size in term})
    sos=dict(C1=[],C2=[],C3=quadratic(vq),C4=[[] for _ in range(size)],C5p=[],C5m=[])
    data=dict(Re=str(reynolds),d=2,epsilon='0.000001',modes=labels,P=poly(perturb,4),r=[[] for _ in range(size)],s=[],young=young,sos=sos)
    for index in range(size):
        bound=dict(zip(sterms,svalues[:,index]))
        diff=defaultdict(float)
        for term,val in perturb.items():
            for key,fac in mismatch(term,index).items():
                diff[key]+=fac*val
        if index in passive:
            if any(diff.values()):
                raise ValueError('Unresolved mismatch for passive amplitude')
            data['s'].append([])
            sos['C5p'].append([])
            sos['C5m'].append([])
            continue
        for sign in (-1,1):
            gram=np.array([[(bound.get(prod(left,right),0.)+sign*diff[prod(left,right)])*(1 if left==right else .5) for right in affine] for left in affine])
            boost=max(0.,1e-7-np.linalg.eigvalsh(gram)[0])
            for term in affine:
                bound[term+term]+=boost
        data['s'].append(poly(bound,3))
        for name,sign in [('C5p',-1),('C5m',1)]:
            values=defaultdict(float,bound)
            for key,val in diff.items():
                values[key]+=sign*val
            sos[name].append(quadratic(values))
        code=parity[index]
        vector=np.array([diff[key] for key in bases[code]])
        grams[code]-=np.outer(vector,vector)/(2*mus[index])
    def exact(values):
        return {tuple(term):Fraction(float(val)) for val,term in values}
    decay=check.build_targets(model,2,Fraction(data['epsilon']),exact(data['P']),[{}]*size,list(map(exact,data['s'])),list(map(Fraction,young)))['C2']
    residual=np.zeros(len(target))
    for exps,val in zip(decay.E,decay.c):
        term=tuple(np.repeat(np.arange(size+1),exps))
        residual[target[term]]=val*scale**(len(term)-4)
    maps={code:grammap(target,basis) for code,basis in bases.items()}
    weights=np.zeros_like(residual)
    for code,mapper in maps.items():
        residual-=mapper@grams[code].ravel()
        weights+=np.asarray(mapper.sum(axis=1)).ravel()
    for code,mapper in maps.items():
        grams[code]+=(mapper.T@(residual/weights)).reshape(grams[code].shape)
    log('C2 minimum',min(np.linalg.eigvalsh(gram)[0] for gram in grams.values()),'max repair',abs(residual).max())
    for iteration in range(int(os.getenv('POLISH','80'))):
        correction=np.zeros_like(residual)
        minimum=1.
        for code,gram in grams.items():
            values,vectors=np.linalg.eigh(gram)
            minimum=min(minimum,values[0])
            mask=values<5e-5
            if not mask.any():
                continue
            step=(vectors[:,mask]*(5e-5-values[mask]))@vectors[:,mask].T
            gram+=step
            correction+=maps[code]@step.ravel()
        for code,mapper in maps.items():
            grams[code]-=(mapper.T@(correction/weights)).reshape(grams[code].shape)
        if minimum>=1e-5:
            break
    log('polished C2 minimum',min(np.linalg.eigvalsh(gram)[0] for gram in grams.values()))
    for code,basis in bases.items():
        sos['C2'].append(block(basis,grams[code],4))
    desired=np.zeros(len(target))
    for term,val in perturb.items():
        desired[target[term]]=val
    for index in range(size+1):
        desired[target[index,index]]-=eps/2
        for other in range(size+1):
            desired[target[prod((index,index),(other,other))]]+=.25
    expr=desired
    conditions=[]
    for code,basis in bases.items():
        expr=expr-grammap(target,basis)@cp.vec(blocks[code],order='C')
        conditions.append(blocks[code]>>.0001*np.eye(len(basis)))
    positivity=cp.Problem(cp.Minimize(0),conditions+[expr==0])
    positivity.solve(solver='SCS',eps=1e-8,max_iters=3000)
    log('C1',positivity.status)
    for code,basis in bases.items():
        sos['C1'].append(block(basis,blocks[code].value,4))
    folder=Path(os.getenv('DEST','scratch/candidate'))
    folder.mkdir(exist_ok=True)
    (folder/'certificate.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
