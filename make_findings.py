#!/usr/bin/env python3
"""The findings log: check findings.csv, add a row, and render the log as the body of the pinned findings issue.

    python3 make_findings.py check [--mutate=status|kind|superseded|id]
    python3 make_findings.py add --status=S --kind=K --topic=T --issues="#N #M" [--refs="URL ..."] [--date=YYYY-MM-DD] \
        [--supersedes=F###] "One plain sentence."
    python3 make_findings.py issue > body.md          # then: gh issue edit 525 --body-file body.md

findings.csv is the canonical list of what the project established, measured or refuted, one plain sentence per row, with
its status word (AGENTS.md), its kind (discovery, result, negative, correction, retraction), its topic, the issues that
hold the work and up to three comment URLs or repository paths. Numbers live in the files the issues name; the row only
states them. A row that a later one supersedes, corrects or retracts names that row in superseded_by and stays in the
file. Rows before 2026-11-08 have no issue; their refs name the directory that holds the work.
"""
import csv, datetime, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, 'findings.csv')
COLS = ['id', 'date', 'finding', 'status', 'kind', 'topic', 'issues', 'refs', 'superseded_by']
STATUS = {'proved', 'certified', 'checked symbolically', 'numerical evidence', 'conjecture', 'conditional', 'measured',
          'negative result', 'correction', 'retraction'}
KIND = ['discovery', 'result', 'negative', 'correction', 'retraction']
REPO = 'https://github.com/nmoinvaz/negative-mass'
RESULTS_SHOWN = 60
SHOWN_CHARS = 200


def load():
    with open(CSV, newline='', encoding='utf-8') as fh:
        r = csv.DictReader(fh)
        if r.fieldnames != COLS:
            sys.exit(f'findings.csv: columns {r.fieldnames}, expected {COLS}')
        return list(r)


def check(rows):
    bad = []
    ids = [r['id'] for r in rows]
    if len(set(ids)) != len(ids):
        bad.append('duplicate ids')
    idset = set(ids)
    for r in rows:
        if not re.fullmatch(r'F\d{3,4}', r['id']):
            bad.append(f"{r['id']}: id not F###")
        if not re.fullmatch(r'2026-\d\d-\d\d', r['date']):
            bad.append(f"{r['id']}: date {r['date']}")
        if r['status'] not in STATUS:
            bad.append(f"{r['id']}: status {r['status']!r}")
        if r['kind'] not in KIND:
            bad.append(f"{r['id']}: kind {r['kind']!r}")
        if not r['finding'].strip() or len(r['finding']) > 400:
            bad.append(f"{r['id']}: finding empty or over 400 characters")
        if r['issues'] and not re.fullmatch(r'#\d+( #\d+)*', r['issues']):
            bad.append(f"{r['id']}: issues {r['issues']!r}")
        if not r['issues'] and not r['refs']:
            bad.append(f"{r['id']}: neither an issue nor a ref")
        if r['superseded_by'] and r['superseded_by'] not in idset:
            bad.append(f"{r['id']}: superseded_by {r['superseded_by']} is not a row")
        if r['superseded_by'] == r['id']:
            bad.append(f"{r['id']}: supersedes itself")
    return bad


def mutate(rows, how):
    rows = [dict(r) for r in rows]
    if how == 'status':
        rows[0]['status'] = 'probably true'
    elif how == 'kind':
        rows[0]['kind'] = 'insight'
    elif how == 'superseded':
        rows[0]['superseded_by'] = 'F9999'
    elif how == 'id':
        rows[1]['id'] = rows[0]['id']
    else:
        sys.exit(f'unknown mutation {how}')
    return rows


def save(rows):
    with open(CSV, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, COLS, lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def add(rows, opts, sentence):
    new = dict(id=f"F{max(int(r['id'][1:]) for r in rows) + 1:03d}",
               date=opts.get('date', datetime.date.today().isoformat()), finding=sentence,
               status=opts.get('status', ''), kind=opts.get('kind', ''), topic=opts.get('topic', ''),
               issues=opts.get('issues', ''), refs=opts.get('refs', ''), superseded_by='')
    old = opts.get('supersedes')
    for r in rows:
        if old and r['id'] == old:
            r['superseded_by'] = new['id']
    if old and not any(r['superseded_by'] == new['id'] for r in rows):
        sys.exit(f'--supersedes={old} is not a row')
    rows = rows + [new]
    bad = check(rows)
    if bad:
        sys.exit('not added: ' + '; '.join(bad))
    save(rows)
    print(new['id'])


def issue_body(rows):
    live = [r for r in rows if not r['superseded_by']]
    old = [r for r in rows if r['superseded_by']]
    n = {k: sum(r['kind'] == k for r in live) for k in KIND}
    out = ['The project\'s findings, newest first: what was established, measured or refuted, one sentence each. This '
           f'body is generated from [`findings.csv`]({REPO}/blob/main/findings.csv) by `make_findings.py issue`; edit '
           'the CSV, not this issue. Status words as in AGENTS.md. Numbers live in the files of the issues named.', '',
           ' · '.join(f'{n[k]} {k}' for k in KIND) + f' · {len(old)} superseded (in the CSV)', '']

    def short(f):                                  # the full sentence is in the CSV
        f = f.replace('|', '/')
        return f if len(f) <= SHOWN_CHARS else f[:SHOWN_CHARS - 1].rstrip() + '…'

    def link(issues):
        return ' '.join(f'[{i}]({REPO}/issues/{i[1:]})' for i in issues.split()) if issues else ''
    for k in KIND:
        part = sorted((r for r in live if r['kind'] == k), key=lambda r: (r['date'], r['id']), reverse=True)
        if not part:
            continue
        out += [f'### {k.capitalize()}', '']
        if k == 'result' and len(part) > RESULTS_SHOWN:      # the issue body is capped at 65536 characters
            out += [f'The {RESULTS_SHOWN} newest of {len(part)}; the rest are in the CSV.', '']
            part = part[:RESULTS_SHOWN]
        out += ['| id | date | finding | status | issues |', '|---|---|---|---|---|']
        out += [f"| {r['id']} | {r['date']} | {short(r['finding'])} | {r['status']} | {link(r['issues'])} |"
                for r in part]
        out.append('')
    body = '\n'.join(out)
    if len(body) > 65000:
        sys.exit(f'issue body {len(body)} characters, over GitHub\'s limit: shorten rows or show fewer result rows')
    return body


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'check'
    opts = dict(a[2:].split('=', 1) for a in sys.argv[2:] if a.startswith('--') and '=' in a)
    args = [a for a in sys.argv[2:] if not a.startswith('--')]
    rows = load()
    if cmd == 'check':
        mut = opts.get('mutate')
        if mut:
            rows = mutate(rows, mut)
        bad = check(rows)
        for b in bad:
            print('FAIL', b)
        print(f'{len(rows)} rows, {len(bad)} problems' + (f' (mutation {mut})' if mut else ''))
        sys.exit(1 if bad else 0)
    if cmd == 'add':
        if len(args) != 1:
            sys.exit('add takes one sentence')
        add(rows, opts, args[0])
        return
    if cmd == 'issue':
        bad = check(rows)
        if bad:
            sys.exit('findings.csv fails its check; run make_findings.py check')
        print(issue_body(rows))
        return
    sys.exit(__doc__)


if __name__ == '__main__':
    main()
