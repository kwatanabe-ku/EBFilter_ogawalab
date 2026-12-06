#! /usr/bin/env python3

import os
import subprocess
import tempfile

# Text as Python 2 read it: no newline translation, any bytes kept (0.2.8.4)
TEXT = {'newline': '', 'encoding': 'utf-8', 'errors': 'surrogateescape'}


def anno2pileup(inputFilePath, outputFilePath, targetBamPath, bamPath, filter_flags, region, thread_num):
    with open(bamPath, 'r', **TEXT) as panel:
        bams_ref = [line.rstrip('\n') for line in panel if line != '\n']
    bams = [targetBamPath] + bams_ref
    suffixes = ['_target'] + ['_' + str(k) for k in range(len(bams_ref))]
    bed_path = outputFilePath + '.region_list.bed'
    outputs = []
    try:
        with open(inputFilePath, 'r', **TEXT) as mutations, open(bed_path, 'w', **TEXT) as bed:
            for line in mutations:
                chrom, start, _, _, alt = line.rstrip('\n').split('\t')[:5]
                anchor = int(start) - (2 if alt == '-' else 1)
                bed.write('{}\t{}\t{}\n'.format(chrom, anchor, anchor + 1))

        command = ['samtools', 'mpileup', '-A', '--output-QNAME', '-B', '-x', '-d', '10000000',
                   '-q', '0', '-Q', '0', '-s', '--ff', filter_flags, '-l', bed_path]
        if region:
            command.extend(['-r', region])

        workers = max(1, thread_num - 1)
        for first in range(0, len(bams), workers):
            processes = []
            try:
                for i in range(first, min(first + workers, len(bams))):
                    bam = bams[i]
                    stderr = tempfile.TemporaryFile()
                    path = outputFilePath + suffixes[i]
                    try:
                        with open(path, 'w') as output:
                            outputs.append(path)
                            proc = subprocess.Popen(command + [bam], stdout=output, stderr=stderr)
                    except BaseException:
                        stderr.close()
                        raise
                    processes.append((bam, proc, stderr))

                for bam, proc, stderr in processes:
                    status = proc.wait()
                    if status:
                        stderr.seek(0, os.SEEK_END)
                        stderr.seek(max(0, stderr.tell() - 8192))
                        raise RuntimeError('samtools mpileup failed for {} (exit {}): {}'.format(
                            bam, status, stderr.read().strip().decode(errors='replace')))
            finally:
                for _, proc, stderr in processes:
                    if proc.poll() is None:
                        proc.terminate()
                    proc.wait()
                    stderr.close()
    except BaseException:
        for path in outputs:
            os.remove(path)
        raise
    finally:
        if os.path.exists(bed_path):
            os.remove(bed_path)
