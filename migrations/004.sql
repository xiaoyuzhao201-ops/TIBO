-- Typed projections for TEL 0.2. Each row keeps its original scientific version.
CREATE VIEW gene_trees AS
 SELECT release,id,json_extract(body,'$.scope') AS scope,
        json_extract(body,'$.treeFile') AS topology,json_extract(body,'$.treeDigest') AS tree_hash,
        json_extract(body,'$.sampleFile') AS material,json_extract(body,'$.sampleDigest') AS material_hash,
        json_extract(body,'$.nodeCount') AS nodes,json_extract(body,'$.sampleCount') AS samples
 FROM records WHERE kind='genealogies';
CREATE VIEW state_assertions AS
 SELECT release,id,json_extract(body,'$.subject') AS subject,json_extract(body,'$.trait') AS trait,
        json_extract(body,'$.status') AS status,json_extract(body,'$.value') AS value,
        json_extract(body,'$.reconstruction') AS reconstruction
 FROM records WHERE kind='states';
CREATE VIEW hypotheses AS
 SELECT release,id,json_extract(body,'$.title.zh') AS title,json_extract(body,'$.basis') AS basis,
        json_extract(body,'$.claim.zh') AS claim,json_extract(body,'$.test.zh') AS test
 FROM records WHERE kind='hypotheses';
CREATE VIEW event_reports AS
 SELECT r.release,r.id AS descriptor,json_extract(r.body,'$.kind') AS category,
        json_extract(r.body,'$.meaning') AS meaning,json_extract(r.body,'$.direction') AS direction,
        l.object AS event
 FROM records r LEFT JOIN links l ON l.release=r.release AND l.subject=r.id AND l.predicate='events'
 WHERE r.kind='structures';
CREATE VIEW time_claims AS
 SELECT release,id,json_extract(body,'$.subject') AS subject,json_extract(body,'$.kind') AS category,
        json_extract(body,'$.younger') AS younger,json_extract(body,'$.older') AS older,
        json_extract(body,'$.method') AS method
 FROM records WHERE kind='temporal';
