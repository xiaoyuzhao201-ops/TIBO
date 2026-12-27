-- TEL 0.16.0. All views are release-scoped. Historic rows stay untouched.
CREATE VIEW research_sources AS
 SELECT r.release,r.id AS study,json_extract(r.body,'$.version') AS version,
        json_extract(r.body,'$.registration') AS registration,
        json_extract(b.value,'$.role') AS role,f.id AS attachment,
        json_extract(f.body,'$.file') AS path,json_extract(f.body,'$.digest') AS sha256_uncompressed,
        json_extract(f.body,'$.bytes') AS bytes_uncompressed,json_extract(f.body,'$.rowCount') AS data_rows
 FROM records AS r JOIN json_each(r.body,'$.bindings') AS b JOIN records AS f
 ON f.release=r.release AND f.kind='evidenceFiles' AND f.id=json_extract(b.value,'$.file')
 WHERE r.kind='studyPlans';
CREATE VIEW classification_scopes AS
 SELECT c.release,c.id,json_extract(c.body,'$.study') AS study,
        json_extract(c.body,'$.window') AS window_code,json_extract(c.body,'$.space') AS space,
        json_extract(c.body,'$.layer') AS layer,r.id AS registration,json_extract(r.body,'$.policy') AS policy,
        json_extract(c.body,'$.terminals') AS tips,json_extract(c.body,'$.groups') AS internal_groups,
        json_extract(c.body,'$.topology') AS topology,json_extract(c.body,'$.contractionOf') AS contracted_from,
        json_extract(c.body,'$.projectionOf') AS projected_from
 FROM records AS c JOIN records AS r ON r.release=c.release AND r.kind='registrations'
 AND r.id=json_extract(c.body,'$.registration') WHERE c.kind='classifications';
CREATE VIEW group_records AS
 SELECT r.release,r.id AS group_id,json_extract(r.body,'$.space') AS space,m.value AS record_id
 FROM records AS r JOIN json_each(r.body,'$.records') AS m WHERE r.kind='memberSets';
CREATE VIEW registration_checks AS
 SELECT release,id,json_extract(body,'$.study') AS study,json_extract(body,'$.group') AS group_id,
        json_extract(body,'$.original') AS original,json_extract(body,'$.target') AS target,
        json_extract(body,'$.state') AS state,json_extract(body,'$.model') AS model,
        json_array_length(body,'$.blockers') AS split_units,json_extract(body,'$.opponent') AS opponent
 FROM records WHERE kind='reidentifications';
CREATE VIEW branch_outcomes AS
 SELECT release,id,json_extract(body,'$.study') AS study,json_extract(body,'$.node') AS node,
        json_extract(body,'$.group') AS group_id,json_extract(body,'$.projection') AS projection,
        json_extract(body,'$.matched') AS matched,json_extract(body,'$.native') AS native,
        json_extract(body,'$.decision') AS decision,json_extract(body,'$.keepWorking') AS keep_working,
        json_extract(body,'$.keepStrict') AS keep_strict
 FROM records WHERE kind='branchDecisions';
CREATE VIEW paired_transitions AS
 SELECT r.release,r.id,json_extract(r.body,'$.study') AS study,json_extract(r.body,'$.test') AS test,
        json_extract(r.body,'$.choices') AS choices,json_extract(r.body,'$.switched') AS switched,
        json_extract(r.body,'$.matchedLeft') AS direction_left,json_extract(r.body,'$.matchedRight') AS direction_right,
        json_extract(r.body,'$.directMean.numerator') AS mean_numerator,
        json_extract(r.body,'$.directMean.denominator') AS mean_denominator
 FROM records AS r WHERE r.kind='quartetTransitions';
CREATE VIEW history_optima AS
 SELECT r.release,r.id,json_extract(r.body,'$.study') AS study,json_extract(r.body,'$.view') AS tree_view,
        json_extract(r.body,'$.traitCode') AS trait,json_extract(r.body,'$.observations') AS observations,
        json_extract(r.body,'$.coverage') AS coverage,json_extract(r.body,'$.costGain') AS cost_gain,
        json_extract(r.body,'$.costLoss') AS cost_loss,
        json_extract(r.body,'$.root') AS root_constraint,json_extract(r.body,'$.score') AS score,
        json_extract(p.value,'$.root') AS root_state,json_extract(p.value,'$.gains') AS gains,
        json_extract(p.value,'$.losses') AS losses
 FROM records AS r JOIN json_each(r.body,'$.optima') AS p WHERE r.kind='historyProfiles';
CREATE VIEW form_optima AS
 SELECT r.release,r.id,json_extract(r.body,'$.view') AS tree_view,
        json_extract(r.body,'$.coverage') AS coverage,json_extract(r.body,'$.observations') AS observations,
        json_extract(r.body,'$.root') AS root_constraint,json_extract(r.body,'$.cost') AS cost_model,
        json_extract(r.body,'$.score') AS score,json_extract(p.value,'$.root') AS root_state,
        json_extract(p.value,'$.fromLand') AS from_land,json_extract(p.value,'$.fromEmergent') AS from_emergent,
        json_extract(p.value,'$.fromSubmerged') AS from_submerged,json_extract(p.value,'$.exits') AS exits
 FROM records AS r JOIN json_each(r.body,'$.optima') AS p WHERE r.kind='formProfiles';
CREATE VIEW projected_opponents AS
 SELECT r.release,r.id AS decision,json_extract(r.body,'$.node') AS node,
        json_extract(c.value,'$.opponent') AS projected_sha256,
        json_extract(c.value,'$.branches') AS source_branches,json_extract(c.value,'$.base') AS base,
        json_extract(c.value,'$.nearLeft') AS near_left,json_extract(c.value,'$.nearRight') AS near_right,
        json_extract(c.value,'$.common') AS diagnostic_intersection
 FROM records AS r JOIN json_each(r.body,'$.comparisons') AS c WHERE r.kind='branchDecisions';
CREATE VIEW quartet_observations AS
 SELECT r.release,r.id AS test,json_extract(r.body,'$.study') AS study,
        json_extract(v.value,'$.side') AS side,json_extract(v.value,'$.window') AS window_code,
        json_extract(v.value,'$.usable') AS usable,json_extract(v.value,'$.direction') AS direction,
        json_extract(v.value,'$.even') AS even_direction,json_extract(v.value,'$.odd') AS odd_direction
 FROM records AS r JOIN json_each(r.body,'$.windows') AS v WHERE r.kind='quartetPanels';
