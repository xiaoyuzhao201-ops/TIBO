"""Compare 1KP 2019 supplementary tables 2–6 with an existing Fig. 8 register."""
import argparse
import csv
import io
import re
from collections import Counter
from datetime import date, timedelta
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
DIGEST = {
    2: 'bd0f06fd0322cb920d0b99a2fcb3b5401ebe24567c71e1234e63c79bf507bf43',
    3: 'da72982323a3e39c4f9088290cf33d8e8e562394c23bb4351c2d29e769c47bc4',
    4: '98bf0e82f8efc81e8abdd4c2e028e679c02f79c6f010f6b73617dd06acb7fb0c',
    5: '6155365421799723dfd3bdeb32aa2dcfddb65ebdd38d3bdabc8c3326882488dc',
    6: '599a9f3cf0dc469237b6b9f6b27b4f9f74c28f1f051367c1407f9d3ca20743c3',
}


def check(ok, why):
    if not ok:
        raise ValueError(why)


def worksheets(folder, table):
    path = folder/f'41586_2019_1693_MOESM{table+2}_ESM.xlsx'
    check(sha256(path.read_bytes()).hexdigest() == DIGEST[table], path)
    with ZipFile(path) as z:
        def xml(name):
            return ET.fromstring(z.read('xl/'+name+'.xml'))
        strings = [''.join(v.text or '' for v in s.findall('.//{*}t')) for s in xml('sharedStrings')]
        styles = xml('styles')
        formats = {s.get('numFmtId'):s.get('formatCode') for s in styles.findall('.//{*}numFmt')}
        style = [formats.get(x.get('numFmtId')) for x in styles.find('{*}cellXfs')]
        for i,sheet in enumerate(xml('workbook').findall('.//{*}sheet'),1):
            name = sheet.get('name').strip()
            if name == 'Guide':
                continue
            data = {}
            for row in xml(f'worksheets/sheet{i}').findall('.//{*}row'):
                record = {}
                for c in row.findall('{*}c'):
                    f = c.get('r').rstrip('0123456789')
                    v = c.findtext('{*}v')
                    if len(f)>1 or f>'J' and table>=5 or not v:
                        continue
                    if c.get('t') == 's':
                        v = strings[int(v)].strip()
                    elif re.fullmatch(r'\d+\.0',v):
                        v = v[:-2]
                    if table==2 and f=='D' and style[int(c.get('s',0))]=='m-d':
                        calendar = date(1899,12,30)+timedelta(days=int(v))
                        record['shown'] = f'{calendar.month}-{calendar.day}'
                    if v:
                        record[f] = v
                if record:
                    data[int(row.get('r'))] = record
            yield name,data


def indexed(folder, table):
    (_,data), = worksheets(folder,table)
    records = {int(r['A']):r for j,r in data.items() if j>1}
    check(all(j==int(r['A'])+1 for j,r in data.items() if j>1),f'T{table} indexes')
    check(set(records)==set(range(1,{2:245,3:1154,4:460}[table])),f'T{table} domain')
    return records


def expand(text):
    result = set()
    for part in text.split(','):
        ends = list(map(int,part.split('-')))
        check(len(ends)<=2 and ends[0]<=ends[-1],text)
        result.update(range(ends[0],ends[-1]+1))
    return result


def pack(indices):
    runs = []
    for k in sorted(indices):
        if runs and runs[-1][1]+1 == k:
            runs[-1][1] = k
        else:
            runs.append([k,k])
    return ','.join(str(a) if a==b else f'{a}-{b}' for a,b in runs)


def compare(ptr, found):
    if ptr==found:
        return 'exact'
    if not ptr & found:
        return 'disjoint'
    if ptr < found:
        return 'pointer_subset'
    if ptr > found:
        return 'pointer_superset'
    return 'overlap'


def split(text):
    return [k.strip() for k in text.split(',') if k.strip()]


def maps_rows(folder, squares):
    null = {}
    rows = []
    seen = set()
    for table in (5,6):
        for sheet,data in worksheets(folder,table):
            analysis = None
            for j,r in data.items():
                if j<=2:
                    continue
                analysis = r.get('A',analysis)
                if 'D' not in r:
                    continue
                node = r['D'].removesuffix('*')
                key = analysis,node
                regime = 'null' if table==5 else '15' if sheet=='15%' else '20'
                check((regime,key) not in seen, key)
                seen.add((regime,key))
                star = r['D'].endswith('*')
                counts = [r.get(k,'') for k in 'GHI']
                if all(counts):
                    check(int(counts[0])+int(counts[1])==int(counts[2]),key)
                if regime=='null':
                    null[key] = counts,star
                else:
                    check(null[key][0]==counts, key)
                p = r['J'].replace('−','-')
                if p!='NA':
                    val = Decimal(p)
                    check(star==(val<Decimal('.05') if table==5 else val>Decimal('.05')),key)
                else:
                    check(not star,key)
                rows.append(dict(table=table,sheet=sheet,row=j,analysis=analysis,node=node,
                                 model=regime,star=int(star),wgd=r.get('E',''),p=p,
                                 without=counts[0],shared=counts[1],total=counts[2],
                                 null_star=int(null[key][1]),square_analysis=int(analysis in squares)))
    check({k for model,k in seen if model=='20'}==set(null), 'MAPS coverage')
    return rows


def check_pdf(folder, markers):
    """Test PDF content stream order independently of node/label geometry."""
    import pymupdf
    path = folder/'41586_2019_1693_MOESM1_ESM.pdf'
    check(sha256(path.read_bytes()).hexdigest() ==
          '3efd7490e5b5df7cbfda94f8633432ba8f3a720878ec63ddd13cbf31541e3878',path)
    styles = {((1,0,0),10):'red', ((1,.549,0),10):'yellow', ((0,0,1),4):'square'}
    codes = {r['code'] for r in markers}
    with pymupdf.open(path) as doc:
        labels = [word[4] for word in doc[19].get_text('words',sort=False) if word[4] in codes]
        glyphs = [(i,styles[tuple(round(v,3) for v in r['fill']),len(r['items'])])
                  for i,r in enumerate(doc[19].get_drawings()) if r['fill']]
    observed = [(i,code,style) for (i,style),code in zip(glyphs,labels,strict=True)]
    check(observed==sorted((int(m['marker']),m['code'],m['style']) for m in markers),'PDF order')
    print('PDF page 20',Counter(style for _,style in glyphs))


def audit(folder, marker_path, pdf):
    with marker_path.open(encoding='utf-8-sig') as stream:
        markers = list(csv.DictReader(stream,delimiter='\t'))
    if pdf:
        check_pdf(folder,markers)
    fig = {m['code']:m for m in markers if m['style']!='square'}
    squares = {m['code'] for m in markers if m['style']=='square'}
    check(len(fig)==244 and len(squares)==15 and len(markers)==259,'Fig. 8')
    t2,t3,t4 = (indexed(folder,n) for n in (2,3,4))
    check(set(fig)=={r['B'] for r in t2.values()},'Fig. 8 vs T2')
    maps = maps_rows(folder,squares)
    events,detail = [],[]
    for idx,r in t2.items():
        code = r['B']
        m = fig[code]
        check((int(m['table_row']),int(m['index']),m['mixture'],m['orthopipe'],m['maps']) ==
              (idx+1,idx,r['C'],r['D'],r.get('E','')),code)
        record = dict(index=idx,code=code,style=m['style'],d_raw=r['D'])
        for n,ptr,cols,source in [(3,r['C'],'GJM',t3),(4,r.get('shown',r['D']),'FGH',t4)]:
            target = expand(ptr)
            found = {i for i,row in source.items() if any(row.get(f)==code for f in cols)}
            check(target<=source.keys() and found,code)
            record[f't{n}_pointer'] = pack(target)
            record[f't{n}_explicit'] = pack(found)
            record[f't{n}_relation'] = compare(target,found)
            if n==4:
                shifted = {k+3 if k>=381 else k for k in target}
                record['t4_shift_test'] = compare(shifted,found)
            for i in sorted(target^found):
                row = source[i]
                detail.append(dict(table=n,code=code,index=i,row=i+1,
                                   side='pointer_only' if i in target else 'explicit_only',
                                   labels=','.join(row[f] for f in cols if f in row),
                                   taxon1=row['B'],taxon2=row['D'] if n==4 else ''))
        record['maps'] = r.get('E','')
        match = [x for x in maps if code in split(x['wgd'])]
        for model in ('null','20','15'):
            record['at_'+model] = ','.join(x['analysis']+'/'+x['node']+'*'*x['star']
                                            for x in match if x['model']==model)
        record['positive'] = int(any(x['table']==6 and x['star'] for x in match))
        events.append(record)
    for n,cols,source in [(3,'GJM',t3),(4,'FGH',t4)]:
        for i,row in source.items():
            for f in cols:
                if f in row and row[f] not in fig:
                    detail.append(dict(table=n,code=row[f],index=i,row=i+1,side='outside_t2',
                                       labels=f,taxon1=row['B'],taxon2=row['D'] if n==4 else ''))
    blue = []
    for ix in sorted({x['analysis'] for x in maps}|squares):
        empty = [x for x in maps if x['analysis']==ix and x['star'] and not x['wgd']]
        line = dict(analysis=ix,square=int(ix in squares))
        for model in ('null','20','15'):
            line['unlabelled_'+model] = ','.join(x['node'] for x in empty if x['model']==model)
        blue.append(line)
    return dict(events=events,differences=detail,maps=maps,squares=blue)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--folder',type=Path,default=ROOT/'.work/onekp-wgd')
    cli.add_argument('--markers',type=Path)
    cli.add_argument('--pdf',action='store_true',help='also check PDF, requires PyMuPDF')
    cli.add_argument('--write',action='store_true')
    args = cli.parse_args()
    report = audit(args.folder,args.markers or args.folder/'trial/markers.tsv',args.pdf)
    for name,rows in report.items():
        dest = ROOT/'docs/research'/f'88-{name}.tsv'
        output = io.StringIO()
        writer = csv.DictWriter(output,list(rows[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
        data = output.getvalue().encode()
        if args.write:
            dest.write_bytes(data)
        else:
            check(dest.read_bytes()==data,dest)
        print(dest.name,len(rows),sha256(data).hexdigest())
    for key in ['t3_relation','t4_relation','t4_shift_test']:
        print(key,Counter(r[key] for r in report['events']))
    print('figure, T2 MAPS pointer, T6 named star',
          Counter((r['style'],bool(r['maps']),r['positive']) for r in report['events']))
    print('model, star, named',Counter((r['model'],r['star'],bool(r['wgd'])) for r in report['maps']))
    print('square, T6 unnamed star',
          Counter((r['square'],bool(r['unlabelled_20'] or r['unlabelled_15'])) for r in report['squares']))


if __name__=='__main__':
    main()
