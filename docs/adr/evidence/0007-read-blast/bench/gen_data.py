"""Generate synthetic, format-faithful inputs at lab scale (deterministic, seeded).

blast:  BLASTP pairwise text reports (what rotifer.io.blast parses), N HSPs
hmmer:  HMMER3 hmmsearch text reports (what rotifer.io.hmmer parses), N domain rows
domtab: domain table (sequence, domain, start, end, evalue) as rows, for rotifer.interval
ndf:    NeighborhoodDF-shaped table, N rows
"""
import sys, random

def gen_blast(path, n_hsps, seed=1):
    rnd = random.Random(seed)
    n = 0; q = 0
    aa = "ACDEFGHIKLMNPQRSTVWY"
    with open(path, "w") as f:
        f.write("BLASTP 2.16.0+\n\n\nDatabase: db.faa\n           1,000,000 sequences; 300,000,000 total letters\n\n\n\n")
        while n < n_hsps:
            q += 1
            qlen = rnd.randint(80, 900)
            f.write(f"Query= WP_{q:09d}.1 hypothetical protein\n\nLength={qlen}\n")
            f.write("                                                                      Score     E\nSequences producing significant alignments:                          (Bits)  Value\n\n")
            nh = rnd.randint(5, 40)
            for h in range(nh):
                hl = rnd.randint(80, 900)
                f.write(f"WP_{rnd.randint(1,10**8):09d}.1 hit protein                                         50.1    1e-09\n")
            f.write("\n")
            for h in range(nh):
                hl = rnd.randint(80, 900)
                f.write(f">WP_{rnd.randint(1,10**8):09d}.1 some hit protein [Escherichia coli]\nLength={hl}\n\n")
                for k in range(rnd.choice([1, 1, 1, 2, 3])):
                    bits = rnd.uniform(25, 400); ev = 10 ** rnd.uniform(-60, 0.5)
                    f.write(f" Score = {bits:.1f} bits ({int(bits*2.3)}),  Expect = {ev:.0e}, Method: Compositional matrix adjust.\n")
                    f.write(" Identities = 30/60 (50%), Positives = 40/60 (67%), Gaps = 0/60 (0%)\n\n")
                    qs = rnd.randint(1, max(1, qlen - 60)); hs = rnd.randint(1, max(1, hl - 60))
                    for blk in range(2):
                        s1 = "".join(rnd.choices(aa, k=30))
                        f.write(f"Query  {qs+blk*30:<4d}{s1}  {qs+blk*30+29}\n            {s1}\nSbjct  {hs+blk*30:<4d}{s1}  {hs+blk*30+29}\n\n")
                    n += 1
            f.write("\nLambda      K        H        a         alpha\n   0.311    0.123    0.322    0.792     4.96 \n\nEffective search space used: 324093\n\n\n")
    return n

def gen_hmmer(path, n_dom, seed=2):
    rnd = random.Random(seed)
    n = 0; m = 0
    with open(path, "w") as f:
        f.write("# hmmsearch :: search profile(s) against a sequence database\n# HMMER 3.4 (Aug 2023); http://hmmer.org/\n# - - - -\n\n")
        while n < n_dom:
            m += 1
            ml = rnd.randint(60, 400)
            f.write(f"Query:       Model{m}  [M={ml}]\nAccession:   PF{m:05d}.31\nDescription: Some domain\nScores for complete sequences (score includes all domains):\n   --- full sequence ---   --- best 1 domain ---    -#dom-\n    E-value  score  bias    E-value  score  bias    exp  N  Sequence    Description\n    ------- ------ -----    ------- ------ -----   ---- --  --------    -----------\n")
            nh = rnd.randint(20, 120); hits = []
            for h in range(nh):
                s = f"WP_{rnd.randint(1,10**8):09d}.1"; hits.append(s)
                f.write(f"    3.5e-34  107.8   0.0    5.3e-34  107.2   0.0    1.3  1  {s}  \n")
            f.write("\n\nDomain annotation for each sequence (and alignments):\n")
            for s in hits:
                f.write(f">> {s}  \n   #    score  bias  c-Evalue  i-Evalue hmmfrom  hmm to    alifrom  ali to    envfrom  env to     acc\n ---   ------ ----- --------- --------- ------- -------    ------- -------    ------- -------    ----\n")
                k = rnd.choice([1, 1, 1, 2, 3]); pos = 1
                for d in range(1, k + 1):
                    a = pos + rnd.randint(1, 50); b = a + rnd.randint(40, 150); pos = b
                    hf = rnd.randint(1, 20); ht = min(ml, hf + (b - a))
                    ev = 10 ** rnd.uniform(-40, -1)
                    f.write(f"   {d} {'!' if ev<1e-3 else '?'}  {rnd.uniform(20,200):.1f}   0.0   {ev/3:.1e}   {ev:.1e}       {hf}     {ht} []     {a}    {b} ..     {a-2}    {b+2} .. 0.99\n")
                    n += 1
                f.write("\n  Alignments for each domain:\n  == domain 1  score: 107.2 bits;  conditional E-value: 2.6e-35\n  Model    1 vlivDDdplvrellkqllekegyvvaeaedgkealell 40 \n                   +l+vDDd  +r+ll+++l+++g++v+++++++++ +ll\n   WP_x   7 ILVVDDDMRLRALLERYLTEQGFQVRSVANAEQMDRLL 46 \n                   8************************************ PP\n\n")
            f.write("\nInternal pipeline statistics summary:\n-------------------------------------\nQuery model(s):                            1  (111 nodes)\n# CPU time: 0.00u 0.00s 00:00:00.00 Elapsed: 00:00:00.00\n//\n")
    return n

if __name__ == "__main__":
    kind, path, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
    print(kind, path, {"blast": gen_blast, "hmmer": gen_hmmer}[kind](path, n))
