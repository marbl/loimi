"""500-bp interior protection must coexist with template-boundary extension.

Real native packages, both orientations and ends; short interior read support
must stay excluded even though template-clipped overhangs supply end context.
"""
import csv
import json
import pathlib
import random
import shutil
import subprocess
import sys
import tempfile

exe = pathlib.Path(sys.argv[1])
tools = pathlib.Path(sys.argv[2])/'build/bin'


def run(args):
    p = subprocess.run(list(map(str,args)),capture_output=True,text=True,cwd=root)
    assert p.returncode == 0, p.stdout+p.stderr
    return p


def sequence(path):
    return ''.join(x for x in path.read_text().splitlines() if not x.startswith('>'))


with tempfile.TemporaryDirectory(prefix='hpc-end-flank-') as tmp:
    root = pathlib.Path(tmp)
    rng = random.Random(89)
    bases = 'A'
    for _ in range(1799):
        bases += rng.choice([b for b in 'ACGT' if b != bases[-1]])
    left, core, right = bases[:300], bases[300:1500], bases[1500:]
    double = lambda s: ''.join(b*2 for b in s)
    reads = [(f'anchor{i}',double(core),1000,2200) for i in range(6)]
    reads += [(f'left{i}',double(left+core),700,2200) for i in range(6)]
    reads += [(f'right{i}',double(core+right),1000,2500) for i in range(6)]
    # Interior short reads would incorrectly lengthen a run if the fix waived
    # flank filtering globally instead of accounting only for boundary clips.
    short = double(core[500:600])+core[600]*3+double(core[601:700])
    reads += [(f'short{i}',short,1500,1700) for i in range(6)]
    reads = [(n,s.translate(str.maketrans('ACGT','TGCA'))[::-1],e,b)
             if n in ('left1','left3','right1','right3','short0') else (n,s,b,e) for n,s,b,e in reads]
    (root/'reads.fa').write_text(''.join(f'>{n}\n{s}\n' for n,s,_,_ in reads))
    (root/'template.fa').write_text('>1\n'+core+'\n')
    (root/'layout').write_text('tig\tends\nlen\t2500\nrds\t24\n'+''.join(
        f'ends_{n}\t{b}\t{e}\t1\n' for n,s,b,e in reads)+'end\n')
    run([tools/'sqStoreCreate','-o',root/'store','-minlength','1','-raw','-pacbio','ends',root/'reads.fa'])
    run([tools/'layoutToPackage','-layout',root/'layout','-store',root/'store','-output',root/'part#.cnspack'])
    args = [exe,'--import',next(root.glob('*.cnspack')),'--template-hpc',root/'template.fa',
            '--tier','short=ends_short*','--tier','anchors=ends_anchor*','--tier','tails=*',
            '--polish-non-hpc']
    # Production defaults must retain a genuinely fast expansion-only path.
    run([a for a in args if a != '--polish-non-hpc'] + ['--output', root/'fast'])
    assert sequence(root/'fast.fasta') == double(core)
    fast_summary = json.loads((root/'fast.summary.json').read_text())
    assert fast_summary['base_alignments'] == 0
    assert not (root/'fast.hp-realignment.tsv').exists()
    assert not (root/'fast.end-extensions.tsv').exists()
    for arm, extra, expected in [
        ('disabled',['--no-extend-ends'],double(core)),
        ('both',[],double(left[1:]+core+right[:-1])),
        ('left',['--end-extension-side','left'],double(left[1:]+core)),
        ('right',['--end-extension-side','right'],double(core+right[:-1]))]:
        cram = ['--cram',root/(arm+'.cram')] if arm=='both' and shutil.which('samtools') else []
        run([*args,*extra,*cram,'--output',root/arm])
        assert sequence(root/(arm+'.fasta')) == expected, arm
        with (root/(arm+'.run-calls.tsv')).open() as stream:
            calls = list(csv.DictReader(stream,delimiter='\t'))
        assert all(int(c['length'])==2 and c['tier']!='NO_EVIDENCE' for c in calls), arm
        assert calls[600]['tier']=='anchors' and calls[600]['depth']=='6', arm
        if arm=='both':
            summary=json.loads((root/(arm+'.summary.json')).read_text())
            assert summary['left_extension_bases']==598 and summary['right_extension_bases']==598
        if cram:
            run(['samtools','quickcheck',root/(arm+'.cram')])
            result=run(['samtools','calmd',root/(arm+'.cram'),root/(arm+'.fasta')])
            assert 'different' not in result.stderr

    # Biological end reads can stop AT the template edge, with no clipped
    # overhang to provide outward context. Both terminal neighborhoods must
    # still expand correctly from their full inward anchors.
    def package_subset(label, selected):
        layout = root/(label+'.layout')
        layout.write_text('tig\t'+label+'\nlen\t2500\nrds\t'+str(len(selected))+'\n'+
                          ''.join(f'ends_{n}\t{b}\t{e}\t1\n'
                                  for n,s,b,e in selected)+'end\n')
        run([tools/'layoutToPackage','-layout',layout,'-store',root/'store',
             '-output',root/(label+'#.cnspack')])
        return next(root.glob(label+'*.cnspack'))

    anchor_reads = [r for r in reads if r[0].startswith('anchor')]
    terminal_package = package_subset('terminal', anchor_reads)
    run([exe,'--import',terminal_package,'--template-hpc',root/'template.fa',
         '--tier','all=*','--output',root/'terminal'])
    assert sequence(root/'terminal.fasta') == double(core)

    # Two independent tails now suffice by default, including reverse-oriented
    # placements. A single tail still cannot extend unless explicitly allowed.
    for depth in (1,2):
        selected = anchor_reads + [r for r in reads if r[0] in
                                    [f'{side}{i}' for side in ('left','right')
                                     for i in range(depth)]]
        package = package_subset(f'depth{depth}', selected)
        for minimum in (None,3):
            label = f'depth{depth}-support{minimum}'
            flags = [] if minimum is None else ['--min-end-support',str(minimum)]
            run([exe,'--import',package,'--template-hpc',root/'template.fa',
                 '--tier','all=*','--extend-ends',*flags,'--output',root/label])
            expected = double(left[1:]+core+right[:-1]) if depth==2 and minimum is None else double(core)
            assert sequence(root/(label+'.fasta')) == expected, label

    # Read placements wholly inside the HPC template leave both ends uncovered.
    # A reversed interior read must receive a POS relative to the trimmed FASTA.
    selected = anchor_reads + [r for r in reads if r[0] == 'short0']
    trimmed_package = package_subset('trim', selected)
    (root/'padded.fa').write_text('>1\n'+left+core+right+'\n')
    (root/'negative.csv').write_text(
        'tig_id,piece,template_offset_hpc,template_hpc_length\n1,trim,-300,1800\n')
    args = [exe,'--import',trimmed_package,'--template-hpc',root/'padded.fa',
            '--layout-offsets',root/'negative.csv','--tier','anchor=ends_anchor*',
            '--tier','other=*','--no-hp-flank-filter']
    cram = ['--cram',root/'trim.cram'] if shutil.which('samtools') else []
    run([*args,'--no-extend-ends',*cram,'--output',root/'trim'])
    assert sequence(root/'trim.fasta') == double(core)
    with (root/'trim.run-calls.tsv').open() as stream:
        calls = list(csv.DictReader(stream, delimiter='\t'))
    assert all(c['length'] == '0' and c['tier'] == 'NO_EVIDENCE'
               for c in calls[:300]+calls[-300:])
    run([*args,'--no-extend-ends','--region','tig00000001:200-450',
         '--output',root/'trim-region'])
    assert sequence(root/'trim-region.fasta') == double(core)[:150]
    if cram:
        records = [r.split('\t') for r in run(['samtools','view',root/'trim.cram']).stdout.splitlines()]
        inner = next(r for r in records if r[0] == 'ends_short0')
        assert inner[3] == '1001' and int(inner[1]) & 16, inner
        run(['samtools','quickcheck',root/'trim.cram'])
        result = run(['samtools','calmd',root/'trim.cram',root/'trim.fasta'])
        assert 'different' not in result.stderr

    # Reads span the unsupported graph margins, so trimming must convert the
    # discarded query runs to overhangs. Verify both oriented telomeric tails
    # are then extended from the retained core using real sequence evidence.
    left_motif, right_motif = 'CCCTAA', 'TTAGGG'
    while left_motif[-1] == core[0]:
        left_motif = left_motif[1:] + left_motif[:1]
    while right_motif[0] == core[-1]:
        right_motif = right_motif[1:] + right_motif[:1]
    left_telo, right_telo = left_motif*100, right_motif*100
    hpc = lambda text: ''.join(b for i,b in enumerate(text) if not i or b != text[i-1])
    left_len, right_len = len(hpc(left_telo)), len(hpc(right_telo))
    fake_left = 'NG'*25
    if fake_left[-1] == core[0]:
        fake_left = fake_left[:-1]
    fake_right = 'CN'*25 if core[-1] != 'C' else 'NC'*25
    padded = fake_left+core+fake_right
    terminal_reads = [(f'anchor{i}',double(core),left_len,left_len+len(core)) for i in range(6)]
    terminal_reads += [(f'left{i}',left_telo+double(core),0,left_len+len(core)) for i in range(6)]
    terminal_reads += [(f'right{i}',double(core)+right_telo,left_len,
                        left_len+len(core)+right_len) for i in range(6)]
    terminal_reads = [(n,s.translate(str.maketrans('ACGT','TGCA'))[::-1],e,b)
                      if n.endswith('1') else (n,s,b,e) for n,s,b,e in terminal_reads]
    (root/'telo-reads.fa').write_text(''.join(f'>{n}\n{s}\n' for n,s,_,_ in terminal_reads))
    (root/'telo-template.fa').write_text('>1\n'+padded+'\n')
    (root/'telo-offset.csv').write_text(
        'tig_id,piece,template_offset_hpc,template_hpc_length\n'
        f'1,telo,{left_len-len(fake_left)},{len(padded)}\n')
    (root/'telo.layout').write_text('tig\ttelo\nlen\t2000\nrds\t18\n'+''.join(
        f'telo_{n}\t{b}\t{e}\t1\n' for n,s,b,e in terminal_reads)+'end\n')
    run([tools/'sqStoreCreate','-o',root/'telo.store','-minlength','1','-raw','-pacbio',
         'telo',root/'telo-reads.fa'])
    run([tools/'layoutToPackage','-layout',root/'telo.layout','-store',root/'telo.store',
         '-output',root/'telopack#.cnspack'])
    package, = [p for p in root.glob('telopack*.cnspack') if p.stat().st_size]
    args = [exe,'--import',package,'--template-hpc',root/'telo-template.fa',
            '--layout-offsets',root/'telo-offset.csv','--tier','all=*','--no-hp-flank-filter']
    cram_trimmed = ['--cram',root/'telo-trimmed.cram'] if shutil.which('samtools') else []
    run([*args,'--no-extend-ends',*cram_trimmed,'--output',root/'telo-trimmed'])
    assert sequence(root/'telo-trimmed.fasta') == double(core)
    if cram_trimmed:
        records = {row[0]: row for row in (
            line.split('\t') for line in
            run(['samtools','view',root/'telo-trimmed.cram']).stdout.splitlines())}
        assert records['telo_left1'][5].startswith(f'{len(left_telo)}S'), records['telo_left1']
        assert records['telo_right1'][5].endswith(f'{len(right_telo)}S'), records['telo_right1']
        result = run(['samtools','calmd',root/'telo-trimmed.cram',root/'telo-trimmed.fasta'])
        assert 'different' not in result.stderr
    cram = ['--cram',root/'telo.cram'] if shutil.which('samtools') else []
    log = run([*args,'--polish-non-hpc',*cram,'--output',root/'telo-extended'])
    extended = sequence(root/'telo-extended.fasta')
    (root/'telo-core.fa').write_text('>1\n'+core+'\n')
    (root/'core-offset.csv').write_text(
        'tig_id,piece,template_offset_hpc,template_hpc_length\n'
        f'1,telo,{left_len},{len(core)}\n')
    run([exe,'--import',package,'--template-hpc',root/'telo-core.fa',
         '--layout-offsets',root/'core-offset.csv','--tier','all=*','--no-hp-flank-filter',
         '--polish-non-hpc','--output',root/'telo-control'])
    assert extended == sequence(root/'telo-control.fasta'), log.stderr
    assert left_motif*95 in extended[:600] and right_motif*95 in extended[-600:], log.stderr

    # One terminal N is enough to prevent raw validation of spanning reads
    # if it is left in the draft. Exercise single Ns at both biological ends.
    (root/'terminal-ns.fa').write_text('>1\nN'+core+'N\n')
    (root/'terminal-ns-offset.csv').write_text(
        'tig_id,piece,template_offset_hpc,template_hpc_length\n'
        f'1,telo,{left_len-1},{len(core)+2}\n')
    run([exe,'--import',package,'--template-hpc',root/'terminal-ns.fa',
         '--layout-offsets',root/'terminal-ns-offset.csv','--tier','all=*',
         '--no-hp-flank-filter','--polish-non-hpc','--output',root/'telo-terminal-ns'])
    assert sequence(root/'telo-terminal-ns.fasta') == extended
    if cram:
        run(['samtools','quickcheck',root/'telo.cram'])
        result = run(['samtools','calmd',root/'telo.cram',root/'telo-extended.fasta'])
        assert 'different' not in result.stderr
