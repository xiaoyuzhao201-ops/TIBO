"""Offline checks of published registration facts and TIBO's existing coding, no new inference."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
RUN = 'SRR4272220'
NAME = 'Ruppia maritima'
UNIT = 'tbu857cb71ee9bc11cea8b1'
GROUP = 'tbg9001cf3c9c7a34b7321b'
TARGET = {'tbm009509': ('nuclear','s31885'), 'tbm014958': ('kew4','k4-s00046')}
FIELDS = ('marine','marine_broad','submerged')
CODE = dict(zip(FIELDS, '011'))
KEYS = ['prior_screen_exact','prior_raw_exact','simultaneous_screen_exact','simultaneous_raw_exact',
        'forward-pooled','forward-balanced','reverse-pooled','reverse-balanced']


def rows(path):
    with (gzip.open if path.suffix == '.gz' else open)(path, 'rt', encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')


def published(root):
    samples = list(rows(HERE/'registration.tsv'))
    runs = {r['run'] for r in samples}
    with gzip.open(root/'site/data/catalog.json.gz','rt',encoding='utf-8') as f:
        hits = [r for r in json.load(f)['rows'] if r[2] == UNIT or r[10] in runs or r[0] in TARGET]
    assert len(hits) == 2 and {r[0] for r in hits} == set(TARGET)
    for r in hits:
        assert (r[3], r[1]) == TARGET[r[0]] and (r[2],r[4],r[10]) == (UNIT,NAME,RUN)
    assert 'tbu'+hashlib.sha256('\0'.join(sorted(TARGET)).encode()).hexdigest()[:20] == UNIT
    entries = list(rows(HERE/'traits.tsv'))
    assert len(entries) == 2 and {r['record'] for r in entries} == set(TARGET)
    for r in entries:
        assert (r['study'],r['sample']) == TARGET[r['record']]
        assert r['matrix'] == 'matrix.'+r['study'] and r['line']=={'kew4':'17','nuclear':'152'}[r['study']]
        assert r['unit'] == UNIT and r['run'] == RUN and r['name'] == NAME
        assert all(r[k] == v for k,v in CODE.items())
        assert (r['material_direct'],r['match'],r['author_form']) == ('0','species_definition','')
    assert len(samples) == len(runs) == len({r['sample'] for r in samples}) == 6
    assert sorted(r['submitter'] for r in samples) == ['Rupp'+s+n for s in ('HS','LS') for n in '123']
    main, = [r for r in samples if r['run'] == RUN]
    assert (main['sample'],main['secondary'],main['submitter']) == ('SAMN05791027','SRS1704462','RuppHS1')
    assert all((r['month'],r['region'],r['area'],r['stage'],r['tissue'],r['taxon']) ==
               ('2014-07','Portugal: Faro','Ria Formosa area','adult shoots','Leaf','1902782') for r in samples)
    assert all(r['group']=={'HS':'high','LS':'low'}[r['submitter'][4:6]] for r in samples)
    a,b,c = rows(HERE/'vouchers.tsv')
    assert [r['gbif'] for r in (a,b,c)]==['3014190832','3014203387','6529296312']
    assert a['date']==b['date']=='2008-08-12' and a['locality']==b['locality']
    assert a['accepted']==c['accepted']!=b['accepted'] and c['date']=='2024-04-25'
    assert c['name'].startswith('Ruppia spiralis ') and c['accepted'].startswith('Ruppia cirrhosa ')
    summaries = list(rows(HERE/'profiles.tsv'))
    assert len(summaries) == 16 and {(r['policy'],r['trial']) for r in summaries} == {
        (p,k) for p in ('old','current') for k in KEYS}
    for r in summaries:
        assert r['submerged']=='4=3/1'
        assert (r['units'], r['coded']) == (('388','138') if r['policy']=='old' else ('362','137'))
        assert (r['changed_units'],r['masked'],r['broad']) == ('1','3=2/1 3/0','3=2/1 3/0')
        assert r['narrow'] == ('' if r['trial']=='reverse-balanced' else '4=2/2 3/1 | ')+'4=2/2 3/1 4/0'
    print('OK public: 2 tree records, 1 unit, 1 shared run, extracts internally consistent')


def registries(folder):
    project = ET.parse(folder/'project.xml')
    assert project.findtext('.//PRIMARY_ID') == 'PRJNA342623'
    assert project.findtext('.//SECONDARY_ID') == 'SRP090180'
    assert (project.findtext('.//TAXON_ID'),project.findtext('.//SCIENTIFIC_NAME')) == ('29652',NAME)
    assert 'distinct salinity conditions' in project.findtext('.//DESCRIPTION')
    samples = []
    coords = set()
    for r in sorted(rows(folder/'ena-all.tsv'),key=lambda v:v['sample_accession']):
        s = r['sample_accession']
        xml = ET.parse(folder/(s+'.xml'))
        attrs = {v.findtext('TAG'): v.findtext('VALUE') for v in xml.findall('.//SAMPLE_ATTRIBUTE')}
        code = xml.findtext('.//SUBMITTER_ID')
        assert r['study_accession'] == 'PRJNA342623' and r['secondary_study_accession'] == 'SRP090180'
        assert r['scientific_name'] == xml.findtext('.//SCIENTIFIC_NAME') == 'Ruppia cf. maritima AR-2016'
        assert r['tax_id'] == xml.findtext('.//TAXON_ID') and xml.findtext('.//PRIMARY_ID') == s
        assert r['secondary_sample_accession'] == xml.findtext('.//SECONDARY_ID')
        assert r['location'] == attrs['lat_lon'] and r['country'] == attrs['geo_loc_name']
        assert r['collection_date'] == attrs['collection_date'] and not r['specimen_voucher']
        assert not any(r[k] for k in ('isolation_source','environment_biome','environment_material'))
        if r['run_accession']==RUN:
            assert attrs['temp']=='28.8'
        assert not any('salin' in k.lower() or 'voucher' in k.lower() for k in attrs)
        assert r['sample_title'] == xml.findtext('.//TITLE')
        level = {'HS':'high','LS':'low'}[code[4:6]]
        assert r['sample_title'].endswith(level+'-salinity '+code[-1])
        coords.add(r['location'])
        samples.append(dict(run=r['run_accession'],sample=s,secondary=r['secondary_sample_accession'],
                            submitter=code,taxon=r['tax_id'],month=r['collection_date'],region=r['country'],
                            area=attrs['ecotype'],stage=attrs['dev_stage'],tissue=attrs['tissue'],group=level))
    assert coords == {'37.03 N 7.99 W'}
    month = json.loads((folder/'gbif-month.json').read_text())
    region = json.loads((folder/'gbif-region.json').read_text())
    assert month['count'] == 0 and month['endOfRecords'] and region['count'] == 3 and region['endOfRecords']
    vouchers = sorted(region['results'],key=lambda v:v['key'])
    assert vouchers[0]['decimalLatitude'] == vouchers[1]['decimalLatitude']
    assert vouchers[0]['decimalLongitude'] == vouchers[1]['decimalLongitude']
    assert all(v['basisOfRecord']=='PRESERVED_SPECIMEN' and v['country']=='Portugal' for v in vouchers)
    assert 'salina' in vouchers[2]['habitat']
    records = [dict(gbif=str(v['key']),collection=v['collectionCode'],
                    catalog=v['catalogNumber'].split('/')[-1] if v['collectionCode']=='COI' else v['catalogNumber'],
                    date=v['eventDate'],locality=v['locality'],name=v['scientificName'],
                    accepted=v['acceptedScientificName']) for v in vouchers]
    return {'registration.tsv':samples, 'vouchers.tsv':records}


def originals(folder):
    for filename,check in [('sequence_manifest.txt', {'Sequence_ID':RUN}),
                           ('specimen_manifest.txt', {'Collection_ID':'-','Specimen_ID':'-','Voucher_information':'-'})]:
        (n,r), = [(i,x) for i,x in enumerate(rows(folder/'kew'/filename),2) if x['Species_name']==NAME]
        assert n == 16762 and all(r[k]==v for k,v in check.items())
    with ZipFile(folder/'Figures_tables_files.zip') as z:
        sheet = z.read('Figures_tables_files/Supplementary_Tables.xlsx')
    with ZipFile(io.BytesIO(sheet)) as book:
        strs = [''.join(x.itertext()) for x in ET.fromstring(book.read('xl/sharedStrings.xml'))]
        root = ET.fromstring(book.read('xl/worksheets/sheet1.xml'))
    row = root.find('.//{*}row[@r="8784"]')
    m = {c.get('r')[:-4]:strs[int(c.findtext('{*}v'))] for c in row if c.get('t')=='s'}
    assert (m['A'],m['J'],m['P'],m['U']) == ('s31885',NAME,'AR-2016',RUN) and not m.get('Q')
    print('OK originals: Kew 4.0 manifests line 16762, Z24 Supplementary Table 1 row 8784')


def local(root):
    with gzip.open(root/'data/history/r20261226.20.tel.json.gz','rt',encoding='utf-8') as f:
        doc = json.load(f)
    assert (doc['release'],doc['tel']) == ('r20261226.20','0.15.0')
    def bound(file,digest):
        path = root/file
        assert hashlib.sha256(path.read_bytes()).hexdigest()==digest
        return path
    mat = {m['id']:m for m in doc['matrices']}
    genetic = {g['id']:g for g in doc['genealogies']}
    spectrum, = [s for s in doc['spectra'] if s['id']=='spectrum.g10']
    assert spectrum['group']==GROUP
    links = list(rows(root/'data/registrations/marine/membership.tsv'))
    assert len(links)==len({r['record'] for r in links})==576
    assert Counter(r['source'] for r in links)=={'gen.kew4':301,'gen.nuclear':178,'gen.chen':91,'gen.onekp':6}
    assert 'tbg'+hashlib.sha256('\0'.join(sorted(r['record'] for r in links)).encode()).hexdigest()[:20]==GROUP
    out = []
    for record,(study,sample) in TARGET.items():
        link, = [r for r in links if r['record']==record]
        assert link['old']==link['current']==UNIT and (link['source'],link['sample'])==('gen.'+study,sample)
        g = genetic[link['source']]
        r, = [v for v in rows(bound(g['sampleFile'],g['sampleDigest'])) if v['sample']==sample]
        assert (r['scientific_name'],r['accession'])==(NAME,RUN)
        if study=='nuclear':
            assert (r['row'],r['voucher'],r['herbarium'])==('8784','AR-2016','')
        else:
            assert r['manifest_row']=='16762'
        m = mat['matrix.'+study]
        (i,t), = [(i,v) for i,v in enumerate(rows(bound(m['file'],m['digest'])),2) if v['sample']==sample]
        assert t['scientific_name']==NAME and t['possible_issues'] and not t['chen_sample'] and not t['shared_run']
        assert 'floridamuseum.ufl.edu' in t['source'] and '10.1073/pnas.2220678120' in t['locator']
        assert 'dnr.sc.gov' in t['context_source']
        assert t['species_context']=='euryhaline_submersed'
        out.append(dict(record=record,study=study,sample=sample,unit=UNIT,run=RUN,name=NAME,
                        matrix=m['id'],line=str(i),**{k:t[k] for k in (*FIELDS,'material_direct','match','author_form')}))
    trial = {r['key']:r for r in spectrum['trials']}
    profiles = []
    for policy,base in [('old','data/marine/g10'),('current','data/registrations/marine')]:
        for key in KEYS:
            folder = root/base/key
            if policy=='old':
                for k in ('coding','binary','masked'):
                    info = trial[key]['files'][k]
                    assert bound(info['file'],info['digest'])==folder/(k+'.tsv')
            raw = list(rows(folder/'coding.tsv'))
            coding = [r for r in raw if r['unit']==UNIT]
            assert len(coding)==3 and {r['field']:r['state'] for r in coding}==CODE
            for r in coding:
                assert r['scope']=='all' and r['records'].split(',')==list(TARGET)
                assert r['values'].split(',')==[r['state']]*2
            masked = list(rows(folder/'masked.tsv'))
            changed, = [r for r in masked if r['changed']=='1']
            assert (changed['unit'],changed['state'])==(UNIT,'0')
            def states(field):
                block = [r for r in raw if r['field']==field and r['scope']=='all']
                result = {r['unit']:r['state'] for r in block}
                assert len(result)==len(block)
                return result
            narrow = states('marine')
            assert narrow == {r['unit']:r['state'] for r in masked} and len(narrow)==len(masked)
            assert states('marine_broad') == {**narrow, UNIT:'1'}
            results = [r for r in rows(folder/'binary.tsv') if
                       (r['scope'],r['root'],r['gain'],r['loss'])==('all','0','1','1')]
            def optimal(field):
                return ' | '.join(sorted(r['minimum']+'='+r['pairs'] for r in results if r['field']==field))
            assert all((r['optimal'] != optimal('marine')) == (r['unit']==UNIT) for r in masked)
            assert all(int(r['units'])==len({v[policy] for v in links}) for r in results)
            for r in results:
                if r['field'] in ('marine','marine_broad'):
                    assert int(r['coded'])==len(masked)
                    assert int(r['positive'])==28+int(r['field']=='marine_broad')
            profiles.append(dict(policy=policy, trial=key,units=results[0]['units'],coded=str(len(masked)),
                                 changed_units='1',narrow=optimal('marine'),masked=changed['optimal'],
                                 broad=optimal('marine_broad'),submerged=optimal('submerged')))
    return {'traits.tsv':out,'profiles.tsv':profiles}


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Do not disable assertions.')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=Path.cwd())
    ap.add_argument('--local',action='store_true')
    ap.add_argument('--pristine',type=Path)
    ap.add_argument('--registries',type=Path)
    args=ap.parse_args()
    published(args.root)
    if args.pristine:
        originals(args.pristine)
    for folder,fn in [(args.root if args.local else None,local),(args.registries,registries)]:
        if folder:
            for name,expected in fn(folder).items():
                assert list(rows(HERE/name))==expected, name
                print('OK',name,len(expected))
