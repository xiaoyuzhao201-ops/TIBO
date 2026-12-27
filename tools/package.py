"""Package a closed offline release, a small reader's edition, or G11 continuation data.

Never reads environment files, downloaded work directories, virtual environments,
or Git metadata. Verify each archived file against its digest and bytes on disk.
"""
from pathlib import Path
import argparse
from hashlib import sha256
import json
import os
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED, ZIP_STORED
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from tibo.systematics import ensure,check_file

OUTPUT=ROOT/"交付"
FILES=("AGENTS.md","TIBO.md","README.md","ROADMAP.md","CHANGELOG.md","SCIENTIFIC_PRINCIPLES.md",
       "RESEARCH_LOG.md","OPEN_QUESTIONS.md","DATA_SOURCES.md","KNOWN_LIMITATIONS.md",
       "requirements.txt",".gitignore")
TITLES={"project":"TIBO-本地工程-r20261226.20","atlas":"TIBO-分类结果-G20-G22",
        "checkpoint":"TIBO-G11-接续资料"}
SKIP={".DS_Store","__pycache__",".venv","node_modules"}


def walk(folder):
    ensure(folder.is_dir(),"missing folder "+str(folder))
    for path in sorted(folder.rglob("*")):
        if not path.is_file() or SKIP.intersection(path.relative_to(folder).parts):
            continue
        if path.suffix in (".pyc",".pyo",".dSYM") or path.name.startswith("._"):
            continue
        ensure(not path.is_symlink(),"unexpected symlink "+str(path))
        yield path


def collect(mode):
    if mode=="atlas":
        base=ROOT/"build/atlas"
        for path in walk(base):
            yield str(path.relative_to(base)),path
        for name in ("current.tel","current.tel.json","event-register.tsv"):
            yield "TEL/"+name,ROOT/"build/research"/name
        for name in ("tel.schema.json",):
            yield "TEL/"+name,ROOT/"docs/tel"/name
        yield "check_atlas.py",ROOT/"tools/check_atlas.py"
        yield "来源.tsv",ROOT/"docs/research/sources.tsv"
        yield "使用说明.md",ROOT/"docs/handoff/阅读包.md"
    elif mode=="checkpoint":
        base=ROOT/".work/robust"
        for path in walk(base):
            ensure(path.suffix in (".gz",".tsv",".nwk",".json"),"unexpected run product")
            yield "robust/"+str(path.relative_to(base)),path
        yield "README.md",ROOT/"docs/handoff/G11.md"
    elif mode=="project":
        for name in FILES:
            yield name,ROOT/name
        for name in ("tibo","tools","migrations","tests","docs","web","data",
                     "build/angiosperms","build/research","build/classification","build/atlas"):
            for path in walk(ROOT/name):
                yield str(path.relative_to(ROOT)),path
        for name in ("build/tibo.sqlite","build/indices.json"):
            yield name,ROOT/name
    else:
        raise ValueError(mode)


def records(mode):
    result={}
    for name,file in collect(mode):
        ensure(name not in result and file.is_file() and not file.is_symlink(),"bad member "+name)
        ensure("\n" not in name and "\r" not in name and "\\" not in name and
               not Path(name).is_absolute() and ".." not in Path(name).parts,"bad path")
        result[name]=file
    return result


def entry(key):
    info=ZipInfo(key,date_time=(2026,12,26,0,0,0))
    info.create_system=3
    info.external_attr=0o100644<<16
    info.compress_type=ZIP_STORED if key.endswith(".gz") else ZIP_DEFLATED
    return info


def chunks(f):
    return iter(lambda:f.read(1024**2),b"")


def write(path,index,prefix):
    hashes={}
    with ZipFile(path,"x",allowZip64=True) as z:
        for name,source in sorted(index.items()):
            h=sha256()
            with source.open("rb") as s,z.open(entry(prefix+name),"w") as target:
                for data in chunks(s):
                    h.update(data)
                    target.write(data)
            hashes[name]=h.hexdigest()
        z.writestr(entry(prefix+"CONTENTS.sha256"),
                   "".join(f"{h}  {name}\n" for name,h in hashes.items()).encode("utf-8"))


def verify(path,index,prefix):
    total=0
    with ZipFile(path,"r") as z:
        keys=set(z.namelist())
        ensure(len(keys)==len(z.namelist()) and keys=={prefix+n for n in index}|{prefix+"CONTENTS.sha256"},
               "archive differs from expected selection")
        lines=z.read(prefix+"CONTENTS.sha256").decode("utf-8").splitlines()
        expected={line[66:]:line[:64] for line in lines}
        ensure(len(lines)==len(expected) and expected.keys()==index.keys(),"inventory differs")
        for name,file in index.items():
            with z.open(prefix+name) as f:
                h=sha256()
                for data in chunks(f):
                    h.update(data)
                    total+=len(data)
            ensure(h.hexdigest()==expected[name]==check_file(file),"archive mismatch "+name)
    return dict(archive=path.name,files=len(index),expanded_bytes=total,
                compressed_bytes=path.stat().st_size,sha256=check_file(path))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mode",choices=TITLES,action="append")
    p.add_argument("--out",type=Path,default=OUTPUT)
    p.add_argument("--verify",action="store_true")
    args=p.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    for mode in args.mode or ("atlas","project"):
        index=records(mode)
        prefix=TITLES[mode]+"/"
        name=TITLES[mode]+".zip"
        target=args.out/name
        marker=args.out/(name+".sha256")
        if args.verify:
            result=verify(target,index,prefix)
            ensure(marker.read_text()==result["sha256"]+"  "+name+"\n","different archive digest")
        else:
            with TemporaryDirectory(dir=args.out) as tmp:
                archive=Path(tmp)/name
                write(archive,index,prefix)
                result=verify(archive,index,prefix)
                os.replace(archive,target)
                marker.write_text(result["sha256"]+"  "+name+"\n",encoding="utf-8")
        print(json.dumps(result,ensure_ascii=False),flush=True)


if __name__=="__main__":
    main()
