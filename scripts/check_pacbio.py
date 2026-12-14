"""Check the filtered calls and successful primer designs in the supplied HiFi example."""
from collections import Counter
import csv
import json
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as ET
import sys

root = Path(sys.argv[1] if len(sys.argv)>1 else 'results/pacbio')
with open(root/'strategy1/loci.tsv') as source:
    calls = list(csv.DictReader(source,delimiter='\t'))
keys = [(r['CHROM'],int(r['POS']),r['REF'],r['ALT']) for r in calls]
assert len(set(keys)) == len(keys), 'Duplicate variant key'
for r in calls:
    assert r['CHROM']=='chr3' and r['FILTER']=='PASS'
    assert 100<=abs(len(r['REF'])-len(r['ALT']))<=500
with ZipFile(root/'primer3/primer_markers.xlsx') as archive:
    sheet=ET.fromstring(archive.read('xl/worksheets/sheet1.xml'))
rows=sheet.findall('.//{*}row')[1:]
assert len(rows)==len(keys), 'Missing worksheet rows'
loci=set()
pairs=Counter()
designs=[]
for key,row in zip(keys,rows):
    cells=[''.join(c.itertext()) for c in row.findall('{*}c')]
    assert (cells[0],int(cells[1]),cells[2],cells[3])==key
    for i in (6,15,24):
        assert bool(cells[i])==bool(cells[i+3]), 'Incomplete primer pair'
        if cells[i]:
            designs.append((*key,1+(i-6)//9,cells[i].upper(),cells[i+3].upper(),int(cells[i+8])))
            loci.add(key[:2])
            pairs[key[:2]]+=1
region={k for k in loci if 195000000<=k[1]<=201400000}
observed=len(keys),len(loci),sum(pairs.values()),len(region),sum(pairs[k] for k in region)
print('Filtered records, loci, pairs, interval loci, interval pairs:', *observed)
assert observed==(779,772,2303,241,723), 'Check reference, input, software versions and settings'
# Reference digests from the web example and Table S2, independent of row order.
def fingerprint(rows):
    return sha256(json.dumps(sorted(rows),separators=(',',':')).encode()).hexdigest()

if fingerprint(keys) != '4e462aa85735ff87354a37725bccc1d3deea62d68c56542d77f520e292c581ef' or fingerprint(designs) != 'b7800163f062ae5a630ac9863d53aa71d996795edb7c7e0abe8b510ac8b7586f':
    raise SystemExit('Counts match, but an allele or ranked primer pair differs from the web example. Compare the VCF and workbook before reporting exact reproduction.')
print('PacBio example passed. All 779 alleles and 2,303 ranked pairs match the web example.')
