"""Conditional negative controls. WCVP life form never replaces an observed character."""
from collections import defaultdict
from copy import copy
from .clock_model import analyze, chronogram, summaries
from .systematics import DATA, rows
from .validate import require


def scenarios(matrices,classification,extra=None):
    """Return copies with the narrow character only, retaining all original labels."""
    if extra is None:
        extra=rows(DATA/"ecology-extra"/"wcvp.tsv")
    matched=defaultdict(dict)
    for r in extra:
        study,k=r["study"],r["sample"]
        require(study in ("nuclear","kew4") and k not in matched[study],"duplicate/invalid life form key")
        x=matrices["matrix."+study].records.get(k)
        meta=classification.samples[study].get(k)
        require(x and meta and x["match"]=="unknown" and x["marine"]=="" and not x["possible_issues"],
                "life form would overwrite an observation")
        require(meta["scientific_name"]==r["scientific_name"]==x["scientific_name"]
                and meta["accession"]==r["accession"] and meta["match"]=="accepted"
                and meta["accepted_id"]==r["wcvp_id"]==meta["candidate_ids"]
                and not meta.get("review_flag") and not meta.get("possible_issues"),"life form identity mismatch")
        require(r["evidence"] in ("climbing","epiphytic","tree_shrub","chamaephyte")
                and r["material_direct"]==r["marine"]=="0" and r["source"] and r["lifeform"]
                and "plant_name_id="+r["wcvp_id"]+" " in r["locator"],"uncited or invalid life form")
        matched[study][k]=r
    for study in ("nuclear","kew4"):
        key="matrix."+study
        src=matrices[key]
        require(matched[study],"missing life form alternatives")
        for policy in ("original","strict","inclusive"):
            variant=copy(src)
            variant.records=src.records.copy()
            for k,r in matched[study].items():
                if policy=="original" or (policy=="strict" and r["evidence"]=="chamaephyte"):
                    continue
                variant.records[k]=dict(src.records[k],marine="0",match="lifeform",
                                        source=r["source"],locator=r["locator"])
            require(src.coding("marine","direct",[0,1])==variant.coding("marine","direct",[0,1]),
                    "indirect control changed observed states")
            yield study,policy,variant


def sensitivity(matrices,classification):
    finite=[]
    clock=[]
    for study,policy,m in scenarios(matrices,classification):
        result=m.infer(root=["other"])
        finite.append(dict(study=study,policy=policy,
            added=sum(x["match"]=="lifeform" for x in m.records.values()),positive=result["positive"],
            coded=len(result["observed_tips"]),unknown=result["unknown"],minimum_cost=result["cost"],
            gains_losses_count=" ".join(f"{r['gains']}/{r['losses']}x{r['histories']}" for r in result["spectrum"])))
        if study!="nuclear":
            continue
        for time in ("age154","age247"):
            fit=analyze(m.children,m.root,m.coding("marine","all",[0,1]),chronogram(m,m.ages,time),[1,0])
            fit.update(model="probe."+time+"."+policy,clock=time,scope=policy)
            clock.extend(summaries(fit))
    return finite,clock
