"""Publish the re-estimation over frequently observed material as a separate TEL claim."""
from .catalog import pair
from .inference_science import resource
from .systematics.observed import DIR,SIZE,PEERS,final
from .systematics import rows,check_file
from .validate import read,require


def declare(doc,citation,evidence):
    analysis=DIR/"analysis"
    folder=DIR/"classification"
    base,meta=final(DIR,"full")
    report=read(folder/"summary.json")
    require(report["tested"]==SIZE-2 and report["units"]==SIZE and not report["labels_used"]
            and check_file(analysis/"full/candidate.tsv.gz")==report["witness"],"incorrect subset binding")
    source="tibo.observed"
    citation(doc,source,"TIBO observation-restricted re-estimation","TIBO project",2026,
        "urn:tibo:g20261226.14","g20261226.14","Derived research. Original Kew 4.0 terms apply.",
        ("每个交替半集出现过半的材料单独重建。核对两次留出、邻接、根位置和已登记交集。",
         "Retain samples observed in a majority of each alternating fold. Refit independently and test held-out support, "
         "neighbourhoods, directions and intersections of registrations."),
        ("原研究内群中 17,836 份材料。十个外群登记位置仍参与计分。",
         "17,836 ingroup samples. Ten exterior registrations remain in the objectives."),
        "tibo",("kew4.gene","tibo.search","tibo.ena","zenodo","chen","kp19"))
    evidence(doc,"ev.dense",source,"data/dense/register.tsv · tools/dense_search.py · tools/dense_fit.py",
        ("严格多数条件保证每半任意两份入选材料至少同现一次。未保证所有四元组可比。",
         "Each pair of selected samples co-occurs at least once in either fold. Arbitrary quartets need not co-occur."),
        extraction="programmatic")
    evidence(doc,"ev.coverage",source,"data/dense/analysis · tools/dense_evidence.py · tools/publish_observed.py",
        (f"在两个半集独立重建并交叉核查，{report['kept']:,} 个非根组满足全部条件。筛选范围用到了两半的出现信息。",
         f"Separate training and testing in both directions. {report['kept']:,} proper clusters pass every gate. "
         "Selection uses occurrence data from both halves."),extraction="programmatic")
    def receipt(file,field,value):
        n=sum(r[field]==value for r in rows(file))
        require(n,"missing observed material record")
        return dict(**resource(file),column=field,equals=value,rows=n)
    doc["evidence"][-1]["records"]=[receipt(folder/"decisions.tsv.gz","decision","retained"),
                 receipt(folder/"decisions.tsv.gz","decision","unresolved"),
                 *[receipt(analysis/s/"edges.tsv.gz","passes_all","1") for s in ("half0","half1")],
                 receipt(analysis/"roots/directions.tsv.gz","stable","1")]
    raw="gen.observed"
    screened="gen.dense"
    peers=["gen."+s for s in PEERS]
    def genealogy(key,title,file,register,size,refs,note):
        t,r=resource(file),resource(register)
        doc["genealogies"].append(dict(id=key,title=pair(*title),scope="derived",uses=refs,
            evidence=["ev.dense","ev.genetrees","ev.coverage"],sampleCount=SIZE,nodeCount=size,
            treeFile=t["file"],treeDigest=t["digest"],sampleFile=r["file"],sampleDigest=r["digest"],
            interpretation=pair(*note)))
    genealogy(raw,("G14 共同观测子集的条件拟合","G14 observation-restricted estimate"),
        analysis/"full/candidate.tsv.gz",folder/"samples.tsv.gz",2*SIZE-1,["gen.kew4"],
        ("先删样本再重新拟合。原核树只限定材料和观测来源。",
         "Re-estimated after subsampling. The original study supplies the roster and observations."))
    genealogy(screened,("G14 双向留出核查后的分组","G14 groups after two-way held-out checks"),
        folder/"hierarchy.tsv.gz",folder/"register.tsv.gz",SIZE+1+report["kept"],[raw,*peers],
        ("全部取样一致时才可直接对读。未入选材料留在全材料版。",
         "Compare on identical material only. Other samples remain in full-roster releases."))
    prior=next(e for e in doc["ensembles"] if e["id"]=="loci.kew4")
    files=dict(topologies=resource(DIR/"full-external.tsv.gz"),
        **{k:resource(analysis/"full"/(k+".tsv.gz")) for k in ("evidence","quartets")},
        **{k:resource(folder/(k+".tsv")) for k in ("manifest","outgroups")})
    panel="loci.observed"
    doc["ensembles"].append({**prior,"id":panel,"reference":raw,"files":files,
        "evidence":["ev.dense","ev.coverage","ev.gcf","ev.genetrees"],
        "selectedFrom":prior["id"],"criterion":"strict_majority_in_both_alternating_halves",
        "coverage":resource(DIR/"register.tsv"),
        "assumptions":pair("原 353 棵树按出现次数筛选材料，外群全保留。切分后原序重编。",
            "Induce the original 353 trees on frequently observed samples and all exterior tips in source order.")})
    paths=dict(weights=base/"values.tsv.gz",fitted=DIR/"full/scores.tsv",deletions=analysis/"omissions/searches.tsv",
              branches=analysis/"omissions/branches.tsv.gz",deviations=analysis/"omissions/deviations.tsv.gz")
    doc["inferences"].append(dict(id="fit.g14",format="quartet-search-2",ensemble=panel,screened=screened,
        comparisons=peers,pivot=meta["pivot"],clusters=meta["clusters"],partitions=meta["tripartitions"],
        objective="shared_unrooted_quartets",score=meta["score"],total=meta["total"],solutions=int(meta["ties"]),
        boundary="reference_vs_external",traceback="first_optimal_row",retention="forced_full_single_and_blocks",
        files={k:resource(x) for k,x in paths.items()},evidence=["ev.dense","ev.coverage"],
        assumptions=pair("固定内外取样分割。最优仅对给定候选集成立。全量与两次半集的最优分组取交集后继续核验。",
           "Condition on the study boundary. Restricted optimum only. Additional checks on clusters shared by all three fits.")))
