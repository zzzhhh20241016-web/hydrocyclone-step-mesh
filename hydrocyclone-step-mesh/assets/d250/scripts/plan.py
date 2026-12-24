"""Plan and stage D250 ICEM template variants. Standard library, Python 3.10+."""
import argparse, itertools, json, math, re, shutil
from pathlib import Path
ASSETS=Path(__file__).resolve().parents[1]/'assets'
GRID=re.compile(r'(GRID (\d+) \d+\s+\{)([^}]+)(\})')

def parse(text):
    g={int(i):[int(l.split()[1])-1 for l in val.strip().splitlines()[:-1]] for _,i,val,_ in GRID.findall(text)}
    blocks=[]
    section=text.split('SUPERBLOCKS')[1].split('SUPERFACES')[0]
    for head in re.findall(r'\{([^{}]+)\{[^{}]+\}[^{}]+\}',section):
        a=head.split()
        if a[4]!='5': continue
        terms=a[5:]
        axes=[]
        for k in map(int,a[1:4]):
            axes.append([tuple(map(int,x.split(':')[:2])) for x in terms[:k-1]])
            terms=terms[k-1:]
        if terms: raise ValueError('Unknown block encoding')
        blocks.append(axes)
    if len(blocks)!=89 or len(g)!=8: raise ValueError('Unexpected D250 topology')
    return g,blocks

def count(g,blocks):
    return sum(math.prod(sum(g[i][j] for i,j in axis) for axis in b) for b in blocks)

def stage(target,out):
    text=(ASSETS/'project1.blk').read_text(encoding='ascii')
    g,b=parse(text)
    if count(g,b)!=204230: raise ValueError('Template count mismatch')
    scale=(target/204230)**(1/3)
    h={i:[max(x,round(x*scale)) for x in vals] for i,vals in g.items()}
    axes=h[2]
    options=[range(max(old,n-1),n+2) for old,n in zip(g[2],axes)]
    def score(z):
        return abs(count({**h,2:z},b)-target),sum(abs(a-c) for a,c in zip(axes,z))
    h[2]=list(min(itertools.product(*options),key=score))
    def replace(m):
        lines=m[3].strip().splitlines()
        for j,n in enumerate(h[int(m[2])]):
            lines[j]=lines[j].split()[0]+' '+str(n+1)
        return m[1]+'\n'+'\n'.join(lines)+'\n}'
    model=GRID.sub(replace,text) if target!=204230 else text
    updated,blocks=parse(model)
    if updated!=h: raise ValueError('GRID write check failed')
    for expr,limit in re.findall(r'([+ 0-9:]+)>= (\d+)',model.split('CONSTRAINTS')[1].split('NODES')[0]):
        if sum(h[int(i)][int(j)] for i,j in re.findall(r'(\d+):(\d+)',expr))<int(limit):raise ValueError('Constraint violation')
    n=count(updated,blocks)
    r=dict(template='D250',status='planned_only',target=target,predicted=n,relative_error=abs(n-target)/target,intervals=h)
    out.mkdir(parents=True,exist_ok=False)
    (out/'project1.blk').write_bytes(model.replace('\n','\r\n').encode('ascii'))
    for name in ('project1.tin','mesh.tcl'):shutil.copyfile(ASSETS/name,out/name)
    (out/'plan.json').write_text(json.dumps(r,indent=2))
    print(json.dumps(r))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('target',type=int)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    if not 204230<=a.target<=1000000:ap.error('D250 template supports 204230 to 1000000 only')
    stage(a.target,a.out)
