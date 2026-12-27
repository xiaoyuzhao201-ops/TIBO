"""Published single-site observations. No invented conversion to inter-residue positions."""
from .catalog import pair
from .systematics import DATA,check_file,rows
from .validate import read


def add_reports(doc,citation,evidence):
    raw=read(DATA/"marker.json")["read_observation"]
    evidence(doc,"tang.reads","tang2004",raw["locator"],
        ("PA64S 的 142 条覆盖读段中，原文报告 T 82%、C 18%。Nipponbare-G 的 234 条中未报告 C。",
         "PA64S, 142 reads, 82% T and 18% C. No C seen in 234 reads of Nipponbare-G."),"observation")
    ev=["tang.reads"]
    doc["traits"].append(dict(id="rice.site",label=pair("文献点位读段类别","Reported read state"),
        definition=pair("分母为该材料的覆盖读段，未推及种群或细胞。","Reads for this sample only, not population frequencies."),
        domain=["base.t","base.c"],evidence=ev))
    weights={"base."+k.lower():p for k,p in raw["fractions_as_reported"].items()}
    note=pair("保留原报比例，不从百分比反推整数或历史方向。","Rounded as published. No invented counts or historical polarity.")
    doc["observations"].append(dict(id="rice.reads",material="rice.unit2",taxon="rice",trait="rice.site",
          value="base.t",sampled=dict(unit="reads",count=raw["denominator"],fractions=weights,
          precision="published_rounded"),evidence=ev,note=note))
    doc["states"].append(dict(id="rice.fractions",subject="rice.unit2",trait="rice.site",status="observed",
          value=dict(type="distribution",weights=weights),observations=["rice.reads"],evidence=ev,note=note))
    doc["structures"].append(dict(id="rice.contrast",kind="substitution",meaning="observed",direction="unknown",
        references=["rice.ref2"],reportedPoint=dict(reference="rice.ref2",position=raw["reported_position"],
            origin="unknown",anchor="unknown"),size=dict(unit="bp",value=1,precision="reported"),
        stateBefore={"type":"unknown"},stateAfter={"type":"unknown"},observations=["rice.reads"],evidence=ev,
        context=pair("PA64S 材料内的读段差异。","A within-material read contrast in PA64S."),uncertainty=note))

    data=read(DATA/"natural_marker.json")
    pub=data["sources"][0]
    citation(doc,"ren2021",pub["title"],", ".join(pub["authors"]),2021,pub["doi"],pub["version"],pub["license"],
         ("同一植株主枝间状态比较和位点复核。",pub["method"]),
         ("单株 YAF1 的体细胞谱系。","Somatic lineages within the individual YAF1."))
    obs,hyp,ref=data["observation"],data["hypothesis"],data["reference"]
    evidence(doc,"ren.site","ren2021",", ".join(obs["locators"]),
             ("同株多个组织记录变体 r，两处根样本报告杂合。","Variant r within YAF1, heterozygous in two reported root samples."),"observation")
    evidence(doc,"ren.history","ren2021",", ".join(hyp["locators"]),
             ("作者据八个主枝中超过半数共享的状态定向。",hyp["direction_basis"]),"interpretation")
    evidence(doc,"ren.ref","ren2021",", ".join(ref["locators"]),
             ("保留作者的组装名、版本和原编号，缺少起算约定。","Assembly version and raw position retained. Index origin unspecified."),"metadata")
    ev=["ren.site"]
    doc["taxa"].append(dict(id="willow",rank="species",latin=data["scope"]["taxon"],
        label=pair("柳属研究样本","Study willow"),aliases=[],evidence=ev))
    gap=pair("原报坐标起算、方向、记录编号和长度未齐，缺少向后代传递的证据。",
        "Index origin, strand, record ID and length unresolved. No demonstrated transmission to offspring.")
    doc["references"].append(dict(id="willow.ref",alphabet="DNA",assembly=ref["assembly"],
        region=ref["chromosome"],version=ref["version"],length=None,reason=gap,evidence=["ren.ref"]))
    doc["organisms"].append(dict(id="willow.yaf",taxon="willow",kind="individual",label="YAF1",
                                 evidence=ev))
    doc["traits"].append(dict(id="willow.r",label=pair("r 的报告状态","Reported r state"),
        domain=["detected"],definition=pair("仅指植株内部分组织。","Reported in a subset of tissues."),evidence=ev))
    note=pair("仅一株的体细胞记录。","Somatic observation in a single individual.")
    doc["observations"].append(dict(id="willow.obs",taxon="willow",material="willow.yaf",trait="willow.r",
        value="detected",note=note,evidence=ev))
    doc["states"].append(dict(id="willow.state",subject="willow.yaf",trait="willow.r",status="observed",
        value=dict(type="literal",value="detected"),observations=["willow.obs"],evidence=ev,note=note))
    doc["events"].append(dict(id="willow.change",level=0,knowledge="B",kind="substitution",taxa=["willow"],
        title=pair("单株体细胞谱系中的替换 r","Somatic substitution r"),organisms=["willow.yaf"],
        claim=pair("作者推断一条等位谱系发生了替换。","A change in one allelic lineage, as interpreted by the authors."),
        gap=gap,observations=["willow.obs"],evidence=["ren.site","ren.history"]))
    doc["structures"].append(dict(id="willow.report",kind="substitution",meaning="inferred",direction="polarized",
        references=["willow.ref"],reportedPoint=dict(reference="willow.ref",position=ref["position_as_published"],
            origin="unknown",anchor="unknown"),size=dict(unit="bp",value=ref["width_bp"],precision="reported"),
        stateBefore=dict(type="literal",value=hyp["before"]),stateAfter=dict(type="literal",value=hyp["after"]),
        observations=["willow.obs"],events=["willow.change"],evidence=["ren.site","ren.history","ren.ref"],
        context=note,uncertainty=gap))


def pedigree(doc,citation,evidence):
    """Reported contrasts and strictly pedigree-scoped interpretations in the authors' local frame."""
    record=read(DATA/"pedigree.json")
    row,source=record["source_table"],record["coordinate_evidence"]
    from .validate import require
    require((row["CHROM"],row["POS"],row["REF"],row["ALT"])==
            (source["contig"],source["position"],source["reference"],source["alternate"])
            and row["PCR_validation"]=="validated" and source["format"]=="VCFv4.2","S1 / S2 conflict")
    citation(doc,"weng","Fine-Grained Analysis of Spontaneous Mutation Spectrum and Frequency in Arabidopsis thaliana",
        record["citation"],2019,record["article"],"Genetics 211, 703–714, PMC6366913.1","Author-supported access, factual results only",
        ("发表的谱系内变异研究。","Published pedigree-based comparison."),
        ("107 个家系，选取七个家系的已核验记录。","Reported observations in seven of 107 lines."),"weng")
    citation(doc,"weng.data","Supplemental Material for Weng et al., 2018","Mao-Lun Weng et al.",2018,record["archive"],
        "Figshare v1, S1 and S2, checksums in data/pedigree.json",record["license_data"],
        ("对读两份已发表数据的位点条目。","Cross-check of two published tables."),
        ("21 个作者标记已验证的基因间点位。","21 intergenic sites marked validated by the authors."),"weng",("weng",))
    evidence(doc,"weng.table","weng.data","S1 Unique_mutations.csv, header counted as line 1, line 238",
        ("第 17 号独有的基因间单碱基变化，作者标记已验证。","Intergenic single-site change unique to line 17, validated in S1."),
        "observation")
    evidence(doc,"weng.frame","weng.data","S2 VCFv4.2, CHROM 1 header and line 6262. "+source["specification"],
        ("两表定位和状态一致，以 S2 的正向一基坐标为准。",
         "Matching position and states in both records. S2 uses one-based VCF positions."),"metadata")
    evidence(doc,"weng.direction","weng","Results, Mutation spectrum and rate and Mutation validation",
        ("按原文家系解释极性，五个旁系未见这类独有变异。","Pedigree-based direction with absence in the five subfounder lines."),
        "interpretation")
    evidence(doc,"weng.caveat","weng.data","S2 header, TAIR9_masked.fa. Article Methods, Identification of mutations.",
        ("论文写 TAIR10，附件标注掩蔽版 TAIR9。只用该附件的局部坐标。",
         "Article names TAIR10, attachment names a masked TAIR9. Bind only to the published frame."),"metadata","context")
    # S1 line numbers (including the header) stay fixed inside the v1 release.
    evidence(doc,"weng.contigs","weng.data","S2 VCFv4.2, header lines 37–41 and 44. "+source["specification"],
        ("S2 给出参考片段长度。正向位置从 1 起算。","Lengths from the S2 header. Positive-strand positions are one-based."),"metadata")
    evidence(doc,"weng.double","weng.data","Supplementary Table S6, p. 10, MA 47 Double, S1 lines 815–816",
        ("作者将两个邻接点归组。事件次数和先后未定。","Adjacent observations grouped in the report. Number and order of events unresolved."),"observation")
    table=DATA/"pedigrees.tsv"
    index=list(rows(table))
    select=dict(file="data/pedigrees.tsv",digest=check_file(table),column="s1_row",rows=1)
    require(len(index)==len({r["s1_row"] for r in index})==21 and
            len({(r["chrom"],r["pos"]) for r in index})==21,"nonunique pedigree observations")
    require({r["s1_row"] for r in index if r["disposition"]=="linked_pair"}=={"815","816"} and
            [r["s1_row"] for r in index if r["disposition"]=="existing"]==["238"],"inconsistent pedigree status")
    evidence_index={e["id"]:e for e in doc["evidence"]}
    doc["taxa"].append(dict(id="ath",latin="Arabidopsis thaliana",rank="species",
        label=pair("拟南芥","Thale cress"),aliases=[],evidence=["weng.table"]))
    materials={}
    references={}
    note=pair("原表列作独有变化，未外推为种的特征。","Scoped to the paper's named pedigree.")
    for item in index:
        nr=item["s1_row"]
        ma=item["ma_line"]
        chrom=item["chrom"]
        old=nr=="238"
        grouped=item["disposition"]=="linked_pair"
        suffix="" if old else "."+nr
        length=int(item["contig_length"])
        ref,alt=item["ref"],item["alt"]
        start,end=int(item["start"]),int(item["end"])
        require(item["validation"]=="validated" and end==int(item["pos"])==start+1 and 0<=start<end<=length
                and item["disposition"] in ("candidate","existing","linked_pair") and
                (item["group"]=="S6.MA47.double")==grouped,"unexpected pedigree selection")
        if old:
            require((chrom,end,ref,alt,ma,length,int(item["s2_line"]))==
                    (row["CHROM"],row["POS"],row["REF"],row["ALT"],row["MA_Line"],
                     source["length"],source["line_including_headers"]),"pedigree v1 drift")
        table_ev="weng.table"+suffix
        frame_ev="weng.frame"+suffix
        location=f"S1 line {nr}, S2 line {item['s2_line']}"
        if not old:
            evidence(doc,table_ev,"weng.data",f"S1 Unique_mutations.csv, line {nr} including header, MA {ma}",
                (f"第 {ma} 号家系的基因间记录，原表标记已验证。",f"Intergenic observation for line {ma}, marked validated."),
                "observation",extraction="programmatic")
            evidence(doc,frame_ev,"weng.data",f"S2 VCFv4.2, line {item['s2_line']} including headers, CHROM {chrom}",
                ("位置及两端状态与 S1 相符。两表来自同一研究。","Position and both states agree. The tables come from one study."),
                "metadata",extraction="programmatic")
            evidence_index.update({e["id"]:e for e in doc["evidence"][-2:]})
        for ev in (table_ev,frame_ev):
            evidence_index[ev]["records"]=[dict(**select,equals=nr)]
        evidence_ids=[table_ev]+(["weng.double"] if grouped else [])
        if ma not in materials:
            materials[ma]=dict(id="ath.ma"+ma,taxon="ath",kind="sample",label=f"Col-0, MA {ma} (Weng et al.)",evidence=[])
            doc["organisms"].append(materials[ma])
        materials[ma]["evidence"].append(table_ev)
        if chrom not in references:
            rid="ath.s2"+("" if chrom=="1" else "."+chrom)
            references[chrom]=dict(id=rid,accession="doi:"+record["archive"]+"#S2/"+chrom,
                version="v1 sha256:"+source["sha256"],length=length,alphabet="DNA",
                evidence=["weng.contigs","weng.caveat"])
            doc["references"].append(references[chrom])
        require(references[chrom]["length"]==length,"inconsistent S2 length")
        organism=materials[ma]["id"]
        trait="ath.site"+suffix
        obs="ath.obs"+suffix
        delta="ath.delta"+suffix
        value="alt."+alt.lower()
        doc["traits"].append(dict(id=trait,domain=["ref."+ref.lower(),value],evidence=[frame_ev,table_ev],
            label=pair(f"报告位点状态（S1 第 {nr} 行）",f"Reported state (S1 row {nr})"),
            definition=pair("仅限 S2 中的一个位点。","Scoped to a single locus in S2.")))
        doc["observations"].append(dict(id=obs,material=organism,taxon="ath",trait=trait,value=value,
            note=note,evidence=evidence_ids))
        doc["states"].append(dict(id="ath.state"+suffix,subject=organism,trait=trait,status="observed",
            value=dict(type="literal",value=value),observations=[obs],evidence=evidence_ids,note=note))
        support=evidence_ids+[frame_ev,"weng.contigs","weng.caveat"]+([] if grouped else ["weng.direction"])
        doc["changes"].append(dict(id=delta,kind="substitution",meaning="observed" if grouped else "inferred",
            reference=references[chrom]["id"],start=start,end=end,orientation="+",system="0-based-half-open",
            before=dict(type="literal",value=ref),after=dict(type="literal",value=alt),
            external=location,evidence=support))
        if grouped:
            continue
        doc["events"].append(dict(id="ath.change"+suffix,level=0,knowledge="A",kind="substitution",taxa=["ath"],
            organisms=[organism],observations=[obs],changes=[delta],
            title=pair(f"第 {ma} 号家系的单点替换（S1 第 {nr} 行）",f"Reported substitution in line {ma} (S1 row {nr})"),
            claim=pair("依原文谱系与验证记录推断一次家系内替换。","One within-pedigree substitution under the published interpretation."),
            gap=pair("未确定具体世代、独立性、功能和完整参考文件的一致性。",
                     "Generation, independence, function and identity of full external references unresolved."),
            evidence=support))
