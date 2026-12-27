"""Check TIBO's fixed 576 records. Full coding needs a local copy of Chen et al. Table S1."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
FOCUS = 'tbg9001cf3c9c7a34b7321b'
S1 = 'f82f3957f4f7752407f663fad65870dc386cbe56ed30a3e2ef11a68e55cc6772'
FORMS = ('Terrestrial', 'Emergent', 'Submersed', 'Marine')
FIELDS = ('author_form', 'marine', 'marine_broad', 'submerged')
SCOPES = ('all', 'screened', 'direct', 'direct_screened')
POLICIES = ('previous', 'expanded', 'g27')
TABLES = {'chen': 'chen', 'kew4': 'kew4', 'nuclear': 'zuntini'}
BAD = {'sp', 'sp.', 'spp.', 'cf.', 'aff.'}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def identifier(prefix, members):
    return prefix + digest('\0'.join(sorted(members)).encode())[:20]


def read(path):
    with (gzip.open if path.suffix == '.gz' else open)(path, 'rt', encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def tsv(rows):
    f = io.StringIO()
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return f.getvalue().encode()


def index(rows, key):
    result = {x[key]: x for x in rows}
    check(len(result) == len(rows), 'duplicate ' + key)
    return result


def sheet(content, columns):
    with ZipFile(io.BytesIO(content)) as book:
        shared = [''.join(s.itertext()) for s in ET.fromstring(book.read('xl/sharedStrings.xml'))]
        xml = ET.fromstring(book.read('xl/worksheets/sheet1.xml'))
    result = {}
    for row in xml.findall('.//{*}row'):
        cells = {}
        for c in row.findall('{*}c'):
            k = c.get('r').rstrip('0123456789')
            if k in columns:
                raw = c.findtext('{*}v') or ''
                cells[k] = (shared[int(raw)] if c.get('t') == 's' else raw).strip()
        result[row.get('r')] = cells
    return result


def author_table(path):
    content = Path(path).read_bytes()
    with ZipFile(io.BytesIO(content)) as package:
        if 'Supplementary Tables S1-8.xlsx' in package.namelist():
            content = package.read('Supplementary Tables S1-8.xlsx')
    check(digest(content) == S1, 'Chen S1-8 file mismatch')
    return sheet(content, 'CDH')


def registry(root):
    base = root/'study/registry/inputs'
    with gzip.open(base/'clades.tsv.gz', 'rt', encoding='utf-8') as f:
        header = next(f)
        line, = [x for x in f if x.startswith(FOCUS + '\t')]
    group, = csv.DictReader((header, line), delimiter='\t')
    members = ['tbm%06d' % int(x) for x in group['records'].split(',')]
    check(len(members) == len(set(members)) == 576 and identifier('tbg', members) == FOCUS, 'focus')
    full = index(read(base/'records.tsv.gz'), 'record')
    with gzip.open(root/'site/data/catalog.json.gz', 'rt', encoding='utf-8') as f:
        catalog = json.load(f)['rows']
    entries = {r[0]: r for r in catalog}
    check(len(catalog) == len(entries) == len(full) == 30770 and full.keys() == entries.keys(), 'catalog')
    # G27 changes the three explicitly documented source keys. Check every changed unit.
    edits = index([r for r in read(root/'study/voucher2/changes.tsv') if r['rule'] == 'joint'], 'record')
    check(set(edits) == {'tbm019280', 'tbm019281', 'tbm009489'}, 'G27 delta')
    for k, r in full.items():
        cat = entries[k]
        check((r['sample'], r['expanded'], r['study']) == tuple(cat[1:4]), 'catalog ' + k)
        r['g27'] = r['expanded']
        if k in edits:
            edit = edits[k]
            check((r['sample'], r['expanded'], r['study']) ==
                  (edit['sample'], edit['unit_before'], edit['study']), 'delta ' + k)
            r['g27'] = edit['unit_after']
        r.update(name=cat[4], accessions=cat[10], catalog_issue=cat[9])
    focus = {k: full[k] for k in sorted(members)}
    for policy, total, n in zip(POLICIES, (22729, 22006, 22005), (388, 362, 362)):
        groups = defaultdict(set)
        for k, r in full.items():
            groups[r[policy]].add(k)
        check(len(groups) == total and len({r[policy] for r in focus.values()}) == n, policy)
        for unit, records in groups.items():
            check(unit == identifier('tbu', records), unit)
            check(len({full[k]['study'] for k in records}) == len(records), unit)
            check(records.isdisjoint(focus) or records <= focus.keys(), 'split unit ' + unit)
    check(Counter(r['study'] for r in focus.values()) ==
          {'kew4': 301, 'nuclear': 178, 'chen': 91, 'onekp': 6}, 'study counts')
    check(all(r['expanded'] == r['g27'] for r in focus.values()), 'scope drift')
    return focus


def resolve(root, s1=None):
    focus = registry(root)
    loc = index(read(HERE/'locators.tsv'), 'record')
    check(loc.keys() == focus.keys(), 'locator coverage')
    refs = index(read(HERE/'conditions.tsv'), 'name')
    names, runs = defaultdict(list), {}
    for k, r in focus.items():
        if r['study'] != 'chen':
            continue
        names[r['name']].append(k)
        ids = re.findall(r'\b[DES]RR[0-9]+\b', r['accessions'])
        if s1 is not None:
            a = s1[loc[k]['row']]
            check('c22-' + a['D'] == r['sample'] and a['C'] in FORMS, 'S1 D/C ' + k)
            check(ids == re.findall(r'\b[DES]RR[0-9]+\b', a.get('H', '')), 'S1 H ' + k)
        for run in ids:
            check(run not in runs, 'ambiguous run ' + run)
            runs[run] = k
    used, result = set(), []
    for k, r in focus.items():
        study, name, sample = r['study'], r['name'], r['sample']
        donor = source = reason = ''
        method = 'unknown'
        if study == 'onekp':
            reason = 'no_matrix'
        elif study == 'chen':
            method, donor = 'author_sample', k
        elif len(name.split()) < 2 or name.split()[1].lower() in BAD:
            reason = 'open_name'
        elif r['accessions'] in runs:
            method, donor = 'shared_run', runs[r['accessions']]
        elif len(names[name]) == 1:
            method, donor = 'same_name', names[name][0]
        elif name in refs:
            ref = refs[name]
            method, source = ref['match'], ref['source']
            used.add(name)
        else:
            reason = 'ambiguous_name' if names[name] else 'no_rule'
        issue = []
        if donor:
            if focus[donor]['catalog_issue']:
                issue.append('chen')
            if focus[donor]['name'] != name:
                issue.append('name')
        elif method == 'species_definition':
            issue.append('definition')
        direct = method in ('author_sample', 'shared_run')
        locrow = loc[k]
        values = dict(record=k, study=study, sample=sample, name=name, previous=r['previous'],
                      expanded=r['expanded'], g27=r['g27'], match=method, material_direct=str(int(direct)),
                      issue=','.join(issue), donor=donor, row=locrow['row'], figure=locrow['figure'],
                      source=source, missing=reason)
        check((method, donor, values['issue'], reason, source) == tuple(locrow[x] for x in
              ('match', 'donor', 'issue', 'missing', 'source')), 'locator ' + k)
        if s1 is not None:
            if donor:
                form = s1[loc[donor]['row']]['C']
                sea = str(int(form == 'Marine'))
                states = [form, sea, sea, str(int(form in FORMS[2:]))]
            elif source:
                states = [refs[name][f] for f in FIELDS]
            else:
                states = [''] * 4
            values.update(zip(FIELDS, states))
        result.append(values)
    check(used == refs.keys(), 'unreachable condition')
    return result


def coding(rows, policy, chen_only=False):
    """Return exactly the nonempty evidence groups. An empty state denotes a conflict."""
    check(policy in POLICIES, 'unit policy')
    result = []
    for field in FIELDS:
        for scope in SCOPES:
            blocks = defaultdict(dict)
            for r in rows:
                if chen_only and r['study'] != 'chen':
                    continue
                if 'screened' in scope and r['issue'] or 'direct' in scope and r['material_direct'] != '1':
                    continue
                x = r[field]
                if field == 'author_form':
                    if x not in FORMS:
                        continue
                    x = str(FORMS.index(x))
                elif not x:
                    continue
                else:
                    check(x in ('0', '1'), 'non-binary ' + r['record'])
                key = r[policy]
                check(r['record'] not in blocks[key], 'duplicate record')
                blocks[key][r['record']] = x
            for unit, votes in sorted(blocks.items()):
                records = sorted(votes)
                values = [votes[k] for k in records]
                state = values[0] if len(set(values)) == 1 else ''
                check(state != '' or field == 'author_form', 'binary disagreement ' + unit)
                result.append(dict(field=field, scope=scope, unit=unit, state=state,
                                   records=','.join(records), values=','.join(values)))
    return result


def check_originals(root, rows, path):
    """Verify just the author metadata fields used in tracing the other three studies."""
    kew = path/'kew/sequence_manifest.txt'
    check(digest(kew.read_bytes()) == '972b0fa4c4bd1ee3206167565ec697a3e765971a53014bd4208e2b249eaa7eb5', 'Kew 4')
    manifest = read(kew)
    one = (path/'table.xlsx').read_bytes()
    check(digest(one) == 'f884322ba5861aa4c51a6e58e40ccb92ef38dd32c03be8f0f29c18adce177335', 'OneKP')
    with ZipFile(path/'Figures_tables_files.zip') as z:
        nuc = z.read('Figures_tables_files/Supplementary_Tables.xlsx')
    check(digest(nuc) == '4c395acc3d2bae8105a1294680ce1ab6b059a5918f7a11af47fe1846cb6c4bbf', 'Z24')
    z24, onekp = sheet(nuc, 'AJU'), sheet(one, 'BCE')
    cat = registry(root)
    for r in rows:
        k, n = r['record'], r['row']
        if r['study'] == 'chen':
            continue
        if r['study'] == 'kew4':
            item = manifest[int(n)-2]
            v = r['sample'], item['Species_name'], item['Sequence_ID']
        elif r['study'] == 'onekp':
            v = '1kp-' + onekp[n]['B'], onekp[n]['C'], onekp[n].get('E', '')
        else:
            v = z24[n]['A'], z24[n]['J'], z24[n]['U']
        check(v == (r['sample'], r['name'], cat[k]['accessions'].replace(', ', '_')), 'source ' + k)


def check_local(root, rows):
    """Only check source, matrix, membership and coding. Do not read any event results."""
    with gzip.open(root/'data/history/r20261226.20.tel.json.gz', 'rt', encoding='utf-8') as f:
        doc = json.load(f)
    check((doc['release'], doc['tel']) == ('r20261226.20', '0.15.0'), 'baseline')
    genetic = index(doc['genealogies'], 'id')
    matrices = index(doc['matrices'], 'id')
    trials = index(index(doc['spectra'], 'id')['spectrum.g10']['trials'], 'key')

    def bound(data, name='file', sha='digest'):
        path = root/data[name]
        check(digest(path.read_bytes()) == data[sha], str(path))
        return path

    members = index(read(root/'data/registrations/marine/membership.tsv'), 'record')
    lookup = index(rows, 'record')
    check(lookup.keys() == members.keys(), 'membership')
    for study in (*TABLES, 'onekp'):
        g = genetic['gen.'+study]
        samples = index(read(bound(g, 'sampleFile', 'sampleDigest')), 'sample')
        subset = {r['sample']:r for r in rows if r['study'] == study}
        if study in TABLES:
            matrix = index(read(bound(matrices['matrix.'+study])), 'sample')
            check(subset.keys() == matrix.keys(), study + ' matrix scope')
        for sample, r in subset.items():
            k, a = r['record'], samples[sample]
            m = members[k]
            check((m['source'], m['sample'], m['old'], m['current']) ==
                  ('gen.'+study, sample, r['previous'], r['expanded']), 'unit ' + k)
            n = a.get('row', a.get('manifest_row', a.get('table_row')))
            check((n, a.get('figure_position', ''), a['scientific_name']) ==
                  (r['row'], r['figure'], r['name']), 'source ' + k)
            if study not in TABLES:
                check(r['missing'] == 'no_matrix' and not any(r[x] for x in FIELDS), k)
                continue
            t = matrix[sample]
            check(t['scientific_name'] == r['name'] and bool(t['possible_issues']) == bool(r['issue']), k)
            check(all(t[x] == r[x] for x in (*FIELDS, 'match', 'material_direct')), 'trait ' + k)
            donor = lookup[r['donor']]['sample'] if r['donor'] else ''
            check(donor == t['chen_sample'], 'donor ' + k)
            if donor:
                check(t['fig2_form'] == t['s1_form'] == r['author_form'], 'forms ' + k)
            if r['match'] == 'shared_run':
                check(t['shared_run'] == a['accession'], 'run ' + k)
    check(len(trials) == 9 and 'chen' in trials, 'trials')
    count = 0
    for policy, base in [('previous','data/marine/g10'), ('expanded','data/registrations/marine')]:
        full, control = coding(rows, policy), coding(rows, policy, True)
        for key, entry in trials.items():
            path = root/base/key/'coding.tsv'
            if policy == 'previous':
                check(bound(entry['files']['coding']) == path, 'binding ' + key)
            expected = control if key == 'chen' else full
            check(expected == read(path), str(path))
            count += len(expected)
    print('OK local matrices and 18 coding files, rows', count)


def summary(rows):
    hashes, counts = {}, {}
    for policy in POLICIES:
        view = coding(rows, policy)
        hashes[policy] = digest(tsv(view))
        blocks = defaultdict(Counter)
        for r in view:
            blocks[r['field'], r['scope']][r['state']] += 1
        counts[policy] = {field: [sum(blocks[field, s].values()) for s in SCOPES] for field in FIELDS}
    check(hashes['expanded'] == hashes['g27'], 'local G27 correspondence')
    return dict(group=FOCUS, rows_sha256=digest(tsv(rows)), coding_sha256=hashes,
                scope_order=SCOPES, coded=counts,
                missing=dict(Counter(r['missing'] for r in rows if r['missing'])))


def frozen(root, chen):
    spec = json.loads((HERE/'summary.json').read_text(encoding='utf-8'))
    for fn in ('locators.tsv', 'conditions.tsv'):
        check(digest((HERE/fn).read_bytes()) == spec['files'][fn], fn)
    rows = resolve(root, author_table(chen) if chen is not None else None)
    partial = [{k:v for k, v in r.items() if k not in FIELDS} for r in rows]
    check(digest(tsv(partial)) == spec['mapping_sha256'], 'public crosswalk')
    if chen is not None:
        check(json.loads(json.dumps(summary(rows))) == spec['full'], 'coding totals or digest')
    return rows


def load(root, chen):
    check(chen is not None, 'supply a local Chen workbook or original supplement ZIP')
    return frozen(Path(root), chen)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path.cwd())
    parser.add_argument('--chen', type=Path, help='original S1-8 XLSX or supplementary zip')
    parser.add_argument('--originals', type=Path, help='folder holding three additional source files')
    parser.add_argument('--local', action='store_true', help='verify against the complete TIBO research archive')
    parser.add_argument('--out', type=Path, help='new directory for local research outputs')
    args = parser.parse_args()
    if (args.local or args.out) and not args.chen:
        parser.error('--local and --out require --chen')
    result = frozen(args.root, args.chen)
    print('OK mapping, 576 records, 388 / 362 / 362 units')
    if args.chen:
        print('OK Chen S1, complete states and coding digests')
    else:
        print('No Chen S1 supplied. States and coding not generated.')
    if args.originals:
        check_originals(args.root, result, args.originals)
        print('OK Kew 4, Z24 and OneKP source locators')
    if args.local:
        check_local(args.root, result)
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
        (args.out/'records.tsv').write_bytes(tsv(result))
        for policy in POLICIES:
            (args.out/(policy+'.tsv')).write_bytes(tsv(coding(result, policy)))
        print('Local research only. Check source licensing before any redistribution.')
