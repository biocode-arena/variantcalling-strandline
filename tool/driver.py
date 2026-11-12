#!/usr/bin/env python3
"""Indexed BGZF/BAM input and process-level parallelism; calling is in caller.cpp."""
import ctypes
import gzip
import multiprocessing as mp
import os
import struct
import sys
import time
from pathlib import Path

U32 = struct.Struct('<I')
I32 = struct.Struct('<i')
U64 = struct.Struct('<Q')
ROOT = Path(__file__).resolve().parent


def read_header(path):
    with gzip.open(path, 'rb') as f:
        if f.read(4) != b'BAM\x01':
            raise ValueError('Input is not BAM')
        header = f.read(I32.unpack(f.read(4))[0]).decode('utf8')
        names = []
        for _ in range(I32.unpack(f.read(4))[0]):
            name = f.read(I32.unpack(f.read(4))[0])[:-1].decode()
            length = I32.unpack(f.read(4))[0]
            names.append((name, length))
    platform, sample = 'ILLUMINA', 'SAMPLE'
    found_pl = False
    for line in header.splitlines():
        if line.startswith('@RG\t'):
            tags = dict(s.split(':', 1) for s in line.split('\t')[1:] if ':' in s)
            if not found_pl and 'PL' in tags:
                platform = tags['PL'].upper()
                found_pl = True
            if 'SM' in tags:
                sample = tags['SM']
    return names, platform, sample


def read_reference(path):
    seq = []
    active = False
    with open(path, 'rb') as f:
        for line in f:
            if line.startswith(b'>'):
                if active:
                    break
                active = line[1:].split()[0] == b'chr20'
            elif active:
                seq.append(line.strip())
    if not seq:
        raise ValueError('Reference has no chr20')
    return b''.join(seq).upper()


def read_index(path, target):
    with open(path, 'rb') as f:
        data = f.read()
    if data[:4] != b'BAI\x01':
        raise ValueError('Expected a BAI index')
    p = 8
    for rid in range(I32.unpack_from(data, 4)[0]):
        nb = I32.unpack_from(data, p)[0]
        p += 4
        bins = {}
        for _ in range(nb):
            b, nc = struct.unpack_from('<Ii', data, p)
            p += 8
            chunks = [struct.unpack_from('<QQ', data, p + 16 * k) for k in range(nc)]
            p += 16 * nc
            if b < 37450:
                bins[b] = chunks
        nl = I32.unpack_from(data, p)[0]
        p += 4
        linear = struct.unpack_from('<' + 'Q' * nl, data, p)
        p += 8 * nl
        if rid == target:
            return bins, linear
    raise ValueError('chr20 is absent from the index')


def chunks_for(beg, end):
    end -= 1
    bins = [0]
    for shift, offset in ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)):
        bins.extend(range(offset + (beg >> shift), offset + (end >> shift) + 1))
    li = min(beg >> 14, len(LINEAR) - 1)
    floor = LINEAR[li] if li >= 0 else 0
    chunks = sorted((max(a, floor), b) for bi in bins for a, b in BINS.get(bi, ()) if b > floor)
    merged = []
    for a, b in chunks:
        if merged and a <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(b, merged[-1][1]))
        else:
            merged.append((a, b))
    return merged


class BGZF:
    def __init__(self, path):
        self.file = open(path, 'rb', buffering=1024 * 1024)
        self.block = b''
        self.base = 0
        self.next = 0
        self.offset = 0

    def load(self, address):
        import zlib
        self.file.seek(address)
        fixed = self.file.read(12)
        if not fixed:
            self.block = b''
            self.base = self.next = address
            self.offset = 0
            return
        if fixed[:3] != b'\x1f\x8b\x08':
            raise ValueError('Invalid BGZF block')
        extra = self.file.read(struct.unpack_from('<H', fixed, 10)[0])
        p = 0
        size = 0
        while p + 4 <= len(extra):
            sl = struct.unpack_from('<H', extra, p + 2)[0]
            if extra[p:p+2] == b'BC' and sl == 2:
                size = struct.unpack_from('<H', extra, p + 4)[0] + 1
            p += 4 + sl
        if not size:
            raise ValueError('Missing BGZF size')
        whole = fixed + extra + self.file.read(size - len(fixed) - len(extra))
        self.block = zlib.decompress(whole, 31)
        self.base, self.next, self.offset = address, address + size, 0

    def seek(self, virtual):
        address, offset = virtual >> 16, virtual & 65535
        if address != self.base or not self.block:
            self.load(address)
        self.offset = offset

    def tell(self):
        if self.offset == len(self.block):
            return self.next << 16
        return (self.base << 16) | self.offset

    def read(self, n):
        if self.offset + n <= len(self.block):
            result = self.block[self.offset:self.offset+n]
            self.offset += n
            return result
        pieces = []
        while n:
            left = len(self.block) - self.offset
            if not left:
                self.load(self.next)
                if not self.block:
                    break
                left = len(self.block)
            k = min(n, left)
            pieces.append(self.block[self.offset:self.offset+k])
            self.offset += k
            n -= k
        return b''.join(pieces)


def init_worker():
    global LIB, READER
    LIB = ctypes.CDLL(str(ROOT / 'caller.so'))
    LIB.caller_new.argtypes = [ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int]
    LIB.caller_new.restype = ctypes.c_void_p
    LIB.caller_add.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_size_t]
    LIB.caller_add.restype = ctypes.c_int
    LIB.caller_finish.argtypes = [ctypes.c_void_p]
    LIB.caller_finish.restype = ctypes.c_void_p
    LIB.caller_free.argtypes = [ctypes.c_void_p]
    READER = BGZF(BAM)


def process(task):
    start, end = task
    pad = 1500
    chunks = chunks_for(max(0, start - pad), min(len(REF), end + pad))
    if not chunks:
        return ''
    ctx = LIB.caller_new(REF, len(REF), start, end, RID, PLATFORM)
    if not ctx:
        raise MemoryError('Could not create a calling interval')
    try:
        batch, total = [], 0
        for a, b in chunks:
            READER.seek(a)
            while READER.tell() < b:
                sz = READER.read(4)
                if len(sz) != 4:
                    break
                n = I32.unpack(sz)[0]
                if n < 32 or n > 64 * 1024 * 1024:
                    raise ValueError(f'Invalid BAM record length: {n}')
                r = READER.read(n)
                if len(r) != n:
                    raise ValueError('Truncated BAM record')
                rid, pos = struct.unpack_from('<ii', r)
                if rid == RID and pos < end + pad:
                    batch.extend((sz, r))
                    total += n + 4
                if total >= 4 * 1024 * 1024:
                    data = b''.join(batch)
                    if LIB.caller_add(ctx, data, len(data)):
                        raise ValueError('Error parsing BAM records')
                    batch, total = [], 0
        if batch:
            data = b''.join(batch)
            if LIB.caller_add(ctx, data, len(data)):
                raise ValueError('Error parsing BAM records')
        out = LIB.caller_finish(ctx)
        if not out:
            raise RuntimeError('Variant calling failed')
        return ctypes.string_at(out).decode()
    finally:
        LIB.caller_free(ctx)


def main():
    global BAM, REF, RID, BINS, LINEAR, PLATFORM
    if len(sys.argv) != 5:
        sys.exit('Usage: run.sh reads.bam ref.fa out.vcf threads')
    BAM, fasta, out, threads = sys.argv[1:]
    threads = max(1, int(threads))
    t0 = time.monotonic()
    names, platform, sample = read_header(BAM)
    RID = next(i for i, x in enumerate(names) if x[0] == 'chr20')
    PLATFORM = {'PACBIO': 1, 'ONT': 2}.get(platform, 0)
    REF = read_reference(fasta)
    index = BAM + '.bai'
    if not os.path.exists(index):
        index = str(Path(BAM).with_suffix('.bai'))
    BINS, LINEAR = read_index(index, RID)
    step = 500000
    tasks = [(p, min(p + step, len(REF))) for p in range(0, len(REF), step)]
    tasks = [t for t in tasks if chunks_for(max(0, t[0] - 1500), min(len(REF), t[1] + 1500))]
    print(f'platform={platform}; {len(tasks)} intervals; {threads} workers', file=sys.stderr)
    written = 0
    with open(out, 'w') as f:
        f.write('##fileformat=VCFv4.2\n##source=Strandline\n')
        f.write(f'##contig=<ID=chr20,length={len(REF)}>\n')
        f.write('##FILTER=<ID=LowQual,Description="Insufficient genotype evidence">\n')
        f.write('##INFO=<ID=DP,Number=1,Type=Integer,Description="Informative depth">\n')
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Diploid genotype">\n')
        f.write('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n')
        f.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Informative depth">\n')
        f.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele support">\n')
        f.write(f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n')
        with mp.get_context('fork').Pool(min(threads, max(1, len(tasks))), initializer=init_worker) as pool:
            for result in pool.imap(process, tasks, chunksize=1):
                f.write(result)
                written += result.count('\n')
        if not written:
            p = next((i for i, c in enumerate(REF) if c in b'ACGT'), 0)
            f.write(f'chr20\t{p+1}\t.\t{chr(REF[p])}\t.\t0\tLowQual\tDP=0\tGT:GQ:DP:AD\t0/0:0:0:0\n')
    print(f'{written} variants; {time.monotonic() - t0:.2f} seconds', file=sys.stderr)


if __name__ == '__main__':
    main()
