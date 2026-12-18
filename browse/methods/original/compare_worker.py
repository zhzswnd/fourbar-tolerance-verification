"""Cold process worker for one predeclared input and one complete method."""
import argparse
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
import sys

def read_cases(lock):
    p = json.loads(lock.read_text(encoding="utf-8"))
    data = p["comparison"] + p["design"]["baseline_and_proposals"]
    if len(set(c["id"] for c in data)) != len(data):
        raise ValueError("duplicate case id")
    return p["fixed_methods"], {c["id"]:c for c in data}

def strict_case(case):
    p,h = map(lambda a:tuple(map(F,a)),(case["P"],case["H"]))
    if not (len(p)==len(h)==4 and all(x>y>=0 for x,y in zip(p,h)) and
            p[0]-p[1]-abs(p[2]-p[3])>sum(h) and
            p[2]+p[3]-p[0]-p[1]>sum(h) and F(case["tau"])>0):
        raise ValueError("not a strictly regular four-bar input")
    return p,h

def structural(engine, case):
    sys.path.insert(0,str(engine/"structural"/"scripts"))
    from sign_decisions import rocker
    import sympy, mpmath
    p,h = strict_case(case)
    box = dict(p=list(map(str,p)),l=[str(a-b) for a,b in zip(p,h)],
               u=[str(a+b) for a,b in zip(p,h)])
    out = rocker(dict(box=box, plus=case["tau"], minus=case["tau"], phase=None))
    out["dependency"] = {"sympy":sympy.__version__, "mpmath":mpmath.__version__}
    if out["dependency"]!={"sympy":"1.14.0","mpmath":"1.3.0"}:
        raise ValueError("different structured solver dependencies")
    if out["status"] == "ACCEPT":
        out["status"] = "PASS"
    if out["status"] not in {"PASS","REJECT"}:
        raise ValueError("unsupported structured outcome on locked case")
    return out

class WholeBox:
    def __init__(self, engine, case, opt):
        sys.path.insert(0,str(engine/"direct"))
        from full_box import Direct
        import interval_support as ar
        _,h=strict_case(case)
        d=Direct(case)
        if ar.B != 1 << int(opt["interval_bits"]):
            raise ValueError("not the locked outward precision")
        self.d,self.ar,self.opt,self.case=d,ar,opt,case
        self.vertices = tuple(product(*(end if h0 else end[:1] for end,h0 in zip(d.box,h))))
        self.checked=set()
    def point(self,chart,t,q):
        ar,d=self.ar,self.d
        u,e0,_=d.phase(chart,t,t)
        act,_=ar.rocker(q,u)
        if act[1].v.l<=0 or e0[1].v.l<=0:
            return
        hi=F(ar.dot(e0,act).v.h,ar.B)
        if hi<d.cs:
            return {"chart":chart,"t":str(t),"q":list(map(str,q)),
                    "dot_upper":str(hi),"cos_threshold":str(d.cs),
                    "strict_margin":str(d.cs-hi)}
    def at(self,chart,t):
        k=(chart,t)
        if k in self.checked:
            return
        self.checked.add(k)
        for q in self.vertices:
            try:
                w=self.point(chart,t,q)
            except ArithmeticError:
                # A failed enclosure cannot be a strict witness.
                continue
            if w is not None:
                return w
    def walk(self):
        d,ar,opt=self.d,self.ar,self.opt
        visits,closed,unresolved=0,[],[]
        def finish(state, reason=None, w=None):
            return dict(status=state,visited=visits,reason=reason,
                        vertices_checked_phases=len(self.checked), strict_margins=d.margins,
                        closed_cells=closed, unresolved=unresolved, witness=w)
        for chart in (0,1):
            for theta in map(F,opt["exact_seed_t_strings"]):
                w=self.at(chart,theta)
                if w is not None:
                    return finish("REJECT","strict exact enclosure at feasible vertex and phase",w)
        for sign in (1,-1):
            for chart in (0,1):
                todo=[""]
                while todo:
                    path=todo.pop()
                    if visits>=opt["wholebox_visited_cap"]:
                        unresolved.append([sign,chart,path])
                        unresolved.extend([sign,chart,a] for a in todo)
                        return finish("UNKNOWN","visited-cell budget")
                    visits+=1
                    lo,hi=ar.bounds(path)
                    try:
                        proof=d.prove(sign,chart,lo,hi)
                    except ArithmeticError:
                        proof=None
                    if proof is not None:
                        closed.append([sign,chart,path,proof])
                        continue
                    w=self.at(chart,(lo+hi)/2)
                    if w is not None:
                        return finish("REJECT","strict exact enclosure at feasible vertex and phase",w)
                    if len(path)>=opt["wholebox_depth"]:
                        unresolved.append([sign,chart,path])
                    else:
                        todo.extend([path+"1",path+"0"])
        if unresolved:
            return finish("UNKNOWN","phase depth budget")
        return finish("PASS")
    def replay(self,out):
        d,ar,opt=self.d,self.ar,self.opt
        if out["status"]=="REJECT":
            w=out["witness"]
            q=tuple(map(F,w["q"]))
            t=F(w["t"])
            if w["chart"] not in (0,1) or not -1<=t<=1 or q not in self.vertices:
                raise ValueError("point out of box or chart")
            if self.point(w["chart"],t,q)!=w:
                raise ValueError("strict point challenge failed")
            return {"status":"REJECT", "verified":1}
        if out["status"]!="PASS":
            raise ValueError("cannot replay an inconclusive claim")
        if out["unresolved"] or len(out["closed_cells"])>opt["wholebox_visited_cap"]:
            raise ValueError("incomplete proof or too many leaves")
        groups={(s,j):[] for s in (1,-1) for j in (0,1)}
        for sign,chart,path,proof in out["closed_cells"]:
            if (sign,chart) not in groups or len(path)>opt["wholebox_depth"]:
                raise ValueError("phase leaf outside the declared domain")
            groups[sign,chart].append(path)
            if d.prove(sign,chart,*ar.bounds(path))!=proof:
                raise ValueError("outward leaf comparison failed")
        for paths in groups.values():
            ar.complete(paths)
        return {"status":"PASS", "verified":len(out["closed_cells"])}

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("method",choices=("structural","full_box"))
    cli.add_argument("case")
    cli.add_argument("--protocol",type=Path,required=True)
    cli.add_argument("--engine",type=Path,required=True)
    a=cli.parse_args()
    opt,cases=read_cases(a.protocol)
    case=cases[a.case]
    e=a.engine.resolve()
    if a.method=="structural":
        out=structural(e,case)
    else:
        out=WholeBox(e,case,opt).walk()
    out["case"]=a.case
    out["method"]=a.method
    print(json.dumps(out,sort_keys=True,default=str))

if __name__=="__main__":
    main()

