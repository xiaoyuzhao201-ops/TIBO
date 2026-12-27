-- A scientific release has its own membership and reference graph. Content is shared.
CREATE TABLE releases (
  id TEXT PRIMARY KEY, tel TEXT NOT NULL, dataset TEXT NOT NULL, digest TEXT NOT NULL
);
CREATE TABLE objects (
  digest TEXT PRIMARY KEY, body TEXT NOT NULL CHECK (json_valid(body))
);
CREATE TABLE members (
  release TEXT NOT NULL REFERENCES releases, id TEXT NOT NULL, kind TEXT NOT NULL,
  ordinal INTEGER NOT NULL, digest TEXT NOT NULL REFERENCES objects,
  PRIMARY KEY (release,id), UNIQUE (release,kind,ordinal)
);
CREATE TABLE links (
  release TEXT NOT NULL, subject TEXT NOT NULL, predicate TEXT NOT NULL, object TEXT NOT NULL,
  PRIMARY KEY (release,subject,predicate,object),
  FOREIGN KEY (release,subject) REFERENCES members(release,id),
  FOREIGN KEY (release,object) REFERENCES members(release,id)
);
CREATE INDEX inbound ON links (release,object,predicate);
CREATE VIEW records AS
 SELECT m.release,m.kind,m.id,m.ordinal,o.body FROM members m JOIN objects o USING (digest);
CREATE VIEW evidence_lines AS
 SELECT l.release,l.subject,l.predicate,e.id AS evidence,s.id AS source,
        json_extract(s.body,'$.group') AS provenance_group,
        json_extract(e.body,'$.stance') AS stance,json_extract(e.body,'$.where') AS locator
 FROM links l JOIN records e ON e.release=l.release AND l.object=e.id AND e.kind='evidence'
 JOIN records s ON s.release=l.release AND json_extract(e.body,'$.source')=s.id;
