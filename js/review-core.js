/** Decode a comparison without adding the weight of a repeated test. */
export const scopes = ["base","a","b","common","fresh_a","fresh_b"];
export const facets = {
  all:()=>true, strict:r=>r.strict==="1",
  kew:r=>r.strict==="1" && r.kew_cross==="1",
  three:r=>facets.kew(r) && r.g11_pass==="1" && r.halves==="1",
  other:r=>r.strict==="1" && r.other_cross==="1",
  drop:r=>r.working==="0" && r.g24_working==="1",
  turn:r=>facets.drop(r) && r.supports_to_counter==="1",
  loss:r=>r.strict==="0" && r.g24_strict==="1",
  old:r=>r.g24_cohort==="1", original:r=>r.g23_cohort==="1"
};

export function selectTest(r,tests,params={}) {
  const match = tests.filter(c=>(!params.branch || c.branch===params.branch) &&
    (!params.policy || c.policy===params.policy));
  if (!match.length) return null;
  const same = match.filter(c=>c.main===r.main);
  const pool = same.length ? same : match;
  return pool.find(c=>c.policy==="literal_runs" && c.results.base==="supports" && c.main==="counter")
    || pool.find(c=>c.policy==="literal_runs")
    || pool.find(c=>c.policy==="all") || pool[0];
}
export function unpack(record,db,scope,side) {
  const i = scopes.includes(scope) ? db.tests[record[scope]][3+side] :
    record.controls[db.controls.indexOf(scope)]?.[side];
  if (i==null) return null;
  const d=db.scores[i];
  const p=Object.fromEntries(db.columns.map((k,j)=>[k,d[j]]));
  p.loci = side===1 && record.peer==="chen" ? 1005 : side===1 && record.peer==="onekp" ? 410 : 353;
  return p;
}

export function members(c,db,raw) {
  const [x,z,y]=c.arms.map(k=>raw.sets[k]);
  const fixed = new Set([...x,...z,...y]);
  const univ = raw.universes[c.peer+"-"+c.policy];
  const base = univ.filter(k=>!fixed.has(k));
  const exterior = {base};
  for (const key of scopes.slice(1)) {
    const [,n,d] = db.tests[c[key]];
    if (d>=0) exterior[key]=raw.sets[d];
    else {
      const omit=new Set(raw.sets[~d]);
      exterior[key]=omit.size ? base.filter(k=>!omit.has(k)) : base;
    }
    if (exterior[key].length!==n) throw new Error("Invalid exterior set");
  }
  return {x,z,y,...exterior};
}
