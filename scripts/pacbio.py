"""Strategy I, PacBio HiFi. Use one whole reference contig per job."""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile


def filter_records(vcf, output, table, chrom, lo, hi):
    seen, positions = set(), set()
    with open(vcf) as source, open(output, 'w') as dest, open(table, 'w') as ts:
        writer = csv.writer(ts, delimiter='\t', lineterminator='\n')
        writer.writerow(['CHROM', 'POS', 'REF', 'ALT', 'INDEL_BP', 'FILTER', 'GT'])
        for line in source:
            if line.startswith('#'):
                dest.write(line)
                continue
            v = line.rstrip().split('\t')
            if v[0] != chrom or v[6] != 'PASS':
                continue
            info = dict(item.split('=', 1) for item in v[7].split(';') if '=' in item)
            if info.get('SVTYPE') not in ('INS', 'DEL'):
                continue
            if not all(re.fullmatch('[ACGTNacgtn]+', seq) for seq in v[3:5]):
                continue
            size = abs(len(v[4]) - len(v[3]))
            if not lo <= size <= hi:
                continue
            key = (chrom, int(v[1]), v[3], v[4])
            if key in seen:
                raise ValueError(f'Duplicate allele at {chrom}:{v[1]}')
            seen.add(key)
            positions.add(key[:2])
            gt = dict(zip(v[8].split(':'), v[9].split(':'))).get('GT', '.') if len(v)>9 else '.'
            writer.writerow([*key, size, v[6], gt])
            dest.write(line)
    return {'alleles': len(seen), 'coordinates': len(positions)}


def main():
    p = argparse.ArgumentParser()
    for name in ('reference', 'chromosome', 'sample', 'outdir'):
        p.add_argument('--'+name, required=True)
    p.add_argument('--reads', nargs='+', required=True)
    for name, default in [('threads', 8), ('min', 100), ('max', 500)]:
        p.add_argument('--'+name, type=int, default=default)
    for tool in ('samtools', 'pbmm2', 'pbsv'):
        p.add_argument('--'+tool, default=tool)
    a = p.parse_args()
    if not 1 <= a.min <= a.max <= 100000 or a.threads < 2:
        p.error('Require 1 <= min <= max <= 100000 and at least two cores')
    if not re.fullmatch('[A-Za-z0-9_.-]{1,80}', a.sample):
        p.error('Invalid sample ID')
    files = [Path(x).resolve(strict=True) for x in a.reads]
    if len(files)!=len(set(files)) or not all(str(x).endswith(('.fastq', '.fq', '.fastq.gz', '.fq.gz', '.bam')) for x in files):
        p.error('Expected distinct FASTQ, FASTQ.gz or unaligned CCS BAM files from one sample')
    out = Path(a.outdir)
    job = out / 'pacbio'
    job.mkdir(parents=True, exist_ok=True)
    versions = {t: subprocess.check_output([t,'--version']).splitlines()[0].decode() for t in [a.pbmm2,a.pbsv,a.samtools]}
    if not versions[a.pbsv].startswith('pbsv 2.6.0 '):
        p.error('The tested calling profile requires pbsv 2.6.0')
    report = dict(versions=versions, sample=a.sample, chromosome=a.chromosome,
                  length_bp=[a.min,a.max], commands=[])
    def run(args, stdout=None):
        cmd = list(map(str,args))
        report['commands'].append(cmd)
        print('Running',cmd[0],cmd[1],flush=True)
        subprocess.run(cmd, stdout=stdout, check=True)
    ref = job / 'reference.fa'
    chrom = a.chromosome
    with tempfile.TemporaryDirectory(dir=job) as work:
        scratch = Path(work)
        genome = scratch/'genome.fa'
        genome.symlink_to(Path(a.reference).resolve(strict=True))
        run([a.samtools,'faidx',genome])
        if chrom not in {l.split('\t')[0] for l in Path(str(genome)+'.fai').read_text().splitlines()}:
            p.error(f'Reference does not contain {chrom!r}. Use the exact FASTA record name.')
        with ref.open('w') as handle:
            run([a.samtools,'faidx',genome,chrom],stdout=handle)
        run([a.samtools,'faidx',ref])
        parts = []
        sort = min(2, max(1,a.threads//4))
        for i,reads in enumerate(files):
            bam = scratch/f'input{i}.bam'
            cmd = [a.pbmm2,'align',ref,reads,bam,'--sort','--preset','CCS','--sample',a.sample,
                   '-j',a.threads-sort,'-J',sort]
            if reads.suffix != '.bam':
                cmd += ['--rg', rf'@RG\tID:input{i}\tSM:{a.sample}']
            run(cmd)
            parts.append(bam)
        bam = job/'aligned.bam'
        if len(parts) > 1:
            run([a.samtools,'merge','-@',min(4,a.threads-1),'-f',bam,*parts])
        else:
            os.replace(parts[0],bam)
        run([a.samtools,'index','-@',min(4,a.threads-1),bam])
    sig = job/'variants.svsig.gz'
    vcf = job/'pbsv.vcf'
    run([a.pbsv,'discover','--sample',a.sample,'--region',chrom,bam,sig])
    run([a.pbsv,'call','-j',a.threads,ref,sig,vcf])
    report.update(filter_records(vcf,out/'filtered_indels.vcf',out/'loci.tsv',chrom,a.min,a.max))
    (job/'run.json').write_text(json.dumps(report,indent=2)+'\n')
    print('Retained', report['alleles'], 'alleles at', report['coordinates'], 'positions')


if __name__ == '__main__':
    main()
