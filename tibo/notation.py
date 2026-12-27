"""TEL Lines. One self-describing record per line, with strict JSON bodies."""
import gzip
from pathlib import Path
from .schema import collections_for
from .validate import canonical, loads, require, validate


def encode(doc):
    validate(doc)
    lines=[f"TEL {doc['tel']} {doc['dataset']} {doc['release']}"]
    for collection in collections_for(doc["tel"]):
        for record in doc[collection]:
            content=canonical({k:v for k,v in record.items() if k!="id"})
            lines.append(f"{collection} {record['id']} {content}")
    return "\n".join(lines)+"\n"


def decode(source):
    """Accept LF and CRLF. Do not break a JSON string containing a Unicode line separator."""
    header=None
    for n,raw in enumerate(source.split("\n"),1):
        row=raw.strip(" \t\r")
        if not row or row.startswith("#"):
            continue
        try:
            if header is None:
                header=row.split()
                require(len(header)==4 and header[0]=="TEL","expected TEL version dataset release")
                _,version,dataset,release=header
                collections=collections_for(version)
                doc=dict(tel=version,dataset=dataset,release=release,**{key:[] for key in collections})
            else:
                pieces=row.split(None,2)
                require(len(pieces)==3,"expected collection id JSON-object")
                key,ident,body=pieces
                require(key in collections,"invalid collection")
                obj=loads(body)
                require(isinstance(obj,dict) and "id" not in obj,"expected an object without its own id")
                doc[key].append({"id":ident,**obj})
        except ValueError as e:
            raise ValueError(f"TEL line {n}: {e}") from e
    require(header is not None,"missing TEL header")
    return validate(doc)


def read_document(path):
    data=Path(path).read_bytes()
    if data.startswith(b"\x1f\x8b"):
        data=gzip.decompress(data)
    source=data.decode("utf-8-sig")
    return validate(loads(source)) if source.lstrip().startswith("{") else decode(source)
