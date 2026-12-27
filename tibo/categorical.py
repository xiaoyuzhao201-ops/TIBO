"""Long-form finite observations on explicit sample tips, independent of rank.

The table records a complete grid for one clade. Missing information has an
explicit domain code. Unknown observations impose no cost or state constraint.
"""
from .ancestry import sankoff,origins
from .systematics import check_file,rows
from .validate import require

FORMAT="tip-states-1"
METHOD="categorical_sankoff"


def declaration(m,idx):
    """Models cannot silently recode, exclude, or order states by labels."""
    d=idx[m["matrix"]]
    require(d["format"]==FORMAT and m["trait"] in d["traits"],"character not recorded in this matrix")
    tr=idx[m["trait"]]
    available=set(tr["domain"])-set(tr.get("missing",[]))
    require(len(available)>=2 and set(m["states"])==available and
            set(m.get("root",[]))<=available,"state labels do not cover this finite domain")
    n=len(available)
    require(len(m["costs"])==n and all(len(line)==n and
            all(type(x) is int and ((i==j and x==0) or (i!=j and x>0)) for j,x in enumerate(line))
            for i,line in enumerate(m["costs"])),"incorrect categorical transition matrix")


class Categorical:
    def __init__(self,spec,cache,base,traits):
        tree,_=cache[spec["genealogy"]]
        anchor=spec["anchor"]
        require(anchor in tree.parent and tree.n(anchor)==spec["sampleCount"]>=2,"inconsistent character scope")
        samples=set(tree.descendants(anchor))
        self.root=anchor
        self.children={}
        self.observed={k:{} for k in spec["traits"]}
        stack=[anchor]
        while stack:
            k=stack.pop()
            self.children[k]=tree.children[k]
            stack.extend(tree.children[k])
        path=(base/spec["file"]).resolve()
        require(path.is_relative_to(base) and path.is_file() and check_file(path)==spec["digest"],
                "invalid character table")
        self.records={}
        for r in rows(path):
            require(r.keys()=={"sample","trait","value","locator"} and r["locator"].strip(),
                    "expected a located character observation")
            sid,key,value=r["sample"],r["trait"],r["value"]
            require(key in self.observed and sid in samples and (sid,key) not in self.records,
                    "duplicate or unregistered character observation")
            tr=traits[key]
            require(value in tr["domain"],"character outside the registered domain")
            self.records[sid,key]=r
            if value not in tr.get("missing",[]):
                self.observed[key][tree.leaf[sid]]=value
        require(len(self.records)==len(samples)*len(self.observed),"missing cell in categorical matrix")

    def infer(self,model):
        states=model["states"]
        observed=self.observed[model["trait"]].copy()
        tips=sorted(observed)
        if "root" in model:
            observed[self.root]=model["root"]
        ans=sankoff(self.children,self.root,observed,states,model["costs"])
        return dict(model=model["id"],matrix=model["matrix"],trait=model["trait"],root=self.root,
                    observed_tips=tips,origins={s:origins(ans,s) for s in states},**ans)
