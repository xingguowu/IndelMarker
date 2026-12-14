"""Run independent Primer3 records concurrently and preserve their input order."""
import itertools
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor


def records(handle):
    row = []
    for line in handle:
        row.append(line)
        if line.strip() == b'=':
            yield b''.join(row)
            row = []
    if row:
        raise ValueError('Truncated Primer3 input')


def design(record):
    output = subprocess.run([executable], input=record, stdout=subprocess.PIPE, check=True).stdout
    if not output.rstrip().endswith(b'\n=') or output.count(b'SEQUENCE_ID=') != 1:
        raise ValueError('Incomplete Primer3 output')
    return output


if __name__ == '__main__':
    executable, cores = sys.argv[1:]
    with ThreadPoolExecutor(max_workers=int(cores)) as pool:
        stream = records(sys.stdin.buffer)
        while batch := list(itertools.islice(stream, 8 * int(cores))):
            for result in pool.map(design, batch):
                sys.stdout.buffer.write(result)
