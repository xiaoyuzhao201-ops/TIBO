-- Difference between any two extant releases. Missing IDs are changes too.
DROP VIEW scientific_diff;
CREATE VIEW scientific_diff AS
 SELECT a.release AS old_release,b.release AS new_release,a.id,a.kind,
        a.digest AS old_digest,b.digest AS new_digest,'changed' AS status
 FROM members a JOIN members b ON a.id=b.id AND a.release<>b.release AND a.digest<>b.digest
 UNION ALL
 SELECT r.id,b.release,b.id,b.kind,NULL,b.digest,'added'
 FROM releases r JOIN members b ON r.id<>b.release
 WHERE NOT EXISTS (SELECT 1 FROM members a WHERE a.release=r.id AND a.id=b.id)
 UNION ALL
 SELECT a.release,r.id,a.id,a.kind,a.digest,NULL,'removed'
 FROM members a JOIN releases r ON r.id<>a.release
 WHERE NOT EXISTS (SELECT 1 FROM members b WHERE b.release=r.id AND b.id=a.id);
