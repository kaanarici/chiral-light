"""Read the local outputs and compare signed, rounded numbers in their printed order."""
import csv
import json
import re
from pathlib import Path


HERE = Path(__file__).resolve().parents[1]


def data(folder, file='results.json'):
    return json.loads((HERE / folder / file).read_text())


def rows(path):
    with (HERE / path).open() as f:
        return list(csv.DictReader(f))


def numbers(s):
    s = re.sub(r'(?<=\d)(?:,|\{,\})(?=\d{3}\b)', '', s.replace('−','-'))
    s = re.sub(r'\s*\\times\s*10\^\{(-?\d+)\}', r'e\1', s)
    return re.findall(r'[+-]?\d+(?:\.\d+)?(?:e-?\d+)?', s)


def fmt(spec, *values):
    return [re.sub(r'e([+-])0*(\d+)',r'e\1\2',format(x,spec)) for x in values]


def values(d, keys):
    return [d[k] for k in keys.split()]


class Paper:
    def __init__(self, path, text, errors):
        self.path, self.errors = path, errors
        text = text.replace('$`','$').replace('`$','$').replace('```math','$$')
        self.lines = text.splitlines()
        self.tables = []
        for i,line in enumerate(self.lines):
            if re.match(r'^\|\s*:?-{2}',line):
                table = []
                for row in self.lines[i+1:]:
                    if not row.startswith('|'): break
                    table.append(row.strip().strip('|').split('|'))
                self.tables.append(table)

    def check(self, location, text, expected, exact=False):
        got, want = numbers(text), list(map(str,expected))
        if exact:
            ok = got == want
        else:
            tokens = iter(got)
            ok = all(x in tokens for x in want)
        if not ok:
            self.errors.append(f'{self.path} {location}: expected {want}, found {got}')

    def row(self, table, row, *expected, start=1, end=None, exact=True):
        cells = self.tables[table-1][row-1]
        self.check(f'table {table} row {row}', ' | '.join(cells[start:end]), expected, exact)

    def paragraph(self, key, *expected):
        matches = [s for s in self.lines if key in s]
        if len(matches)!=1:
            self.errors.append(f'{self.path}: {len(matches)} paragraphs containing {key!r}')
        else:
            self.check(key, matches[0], expected)
