CREATE VIEW branches AS
 SELECT release, json_extract(body,'$.tree') AS tree, json_extract(body,'$.parent') AS parent,
        id AS child, json_extract(body,'$.taxon') AS taxon
 FROM records WHERE kind='nodes' AND json_extract(body,'$.parent') IS NOT NULL;
CREATE VIEW event_graph AS
 SELECT release,id,json_extract(body,'$.from') AS subject,json_extract(body,'$.predicate') AS predicate,
        json_extract(body,'$.to') AS object FROM records WHERE kind='relations';
CREATE VIEW scientific_diff AS
 SELECT a.release AS old_release,b.release AS new_release,a.id,a.kind,
        a.digest AS old_digest,b.digest AS new_digest
 FROM members a JOIN members b ON a.id=b.id AND a.release<>b.release AND a.digest<>b.digest;
