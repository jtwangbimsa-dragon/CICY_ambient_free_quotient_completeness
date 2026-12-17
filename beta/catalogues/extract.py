"""Extract only the numerical fields used in the catalogue comparison.
Optional. Supply the two original source files in the documented byte versions.
No Mathematica expression is evaluated.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import json

OXFORD = '9681ede0a604090a136802a14d7b8700a8ac290a337b98030322f2746d86c39c'
CYCLIC = '6bcddbdeb4cd7c3f82cacee7e931458e0a6df5ef8901f0bd27a73b8124abae2b'
base = Path(__file__).resolve().parent


def read(path, expected):
    content = Path(path).read_bytes()
    if hashlib.sha256(content).hexdigest() != expected:
        raise ValueError(f'Unexpected input digest for {path}')
    return content.decode('utf-8')


def fields(expr):
    text = expr.strip()
    assert text[0] == '{' and text[-1] == '}'
    start, depth, quoted = 1, 0, False
    for k, ch in enumerate(text[1:-1], 1):
        if ch == '"':
            quoted = not quoted
        if quoted:
            continue
        if ch == ',' and not depth:
            yield text[start:k].strip()
            start = k+1
        depth += (ch in '{[(') - (ch in '}])')
        assert depth >= 0
    assert not quoted and not depth
    yield text[start:-1].strip()


def array(value):
    return json.loads(value.replace('{','[').replace('}',']'))


def named(expr, key):
    name, value = expr.split('->', 1)
    assert name.strip() == key
    return value.strip()


def matrix_hash(matrix):
    data = json.dumps(matrix, separators=(',',':')).encode('ascii')
    return hashlib.sha256(data).hexdigest()


def oxford(path):
    raw = read(path, OXFORD).split('CicyQuotients=')[-1]
    for entry in fields(raw):
        n, cm, h, k, gs = fields(entry)
        n = int(named(n, 'Num'))
        digest = matrix_hash(array(named(cm, 'Conf')))
        h, k = int(named(h,'H11')), int(named(k,'H21'))
        for j, rec in enumerate(fields(named(gs,'Symmetries')),1):
            group, name, _, _, a, b = fields(rec)
            order, gap_id = array(group)
            yield (n,j,order,gap_id,h,k,int(named(a,'H11')),int(named(b,'H21')),digest)


def gray_wang(path):
    for entry in fields(read(path, CYCLIC)):
        n, cm, gs = fields(entry)
        digest = matrix_hash(array(cm))
        for j, rec in enumerate(fields(gs),1):
            order, _, _, smooth, new = fields(rec)
            assert {smooth, new} <= {'True','False'}
            yield int(n),j,int(order),int(smooth=='True'),int(new=='True'),digest


def save(filename, header, rows, count):
    values = list(rows)
    assert len(values)==len({r[:2] for r in values})==count
    with (base / filename).open('w',encoding='utf-8',newline='') as stream:
        w = csv.writer(stream,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(values)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cicyquotients')
    parser.add_argument('cyclic_sym_data')
    args = parser.parse_args()
    save('oxford.csv','Num record order SmallGroups_index h11 h21 quotient_h11 quotient_h21 matrix_sha256',
         oxford(args.cicyquotients),1695)
    save('gray_wang.csv','Num record order smooth new matrix_sha256',
         gray_wang(args.cyclic_sym_data),129)
