"""Write hand-made BLAST reports that exercise the parser's corner cases."""
import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # data/ sits next to bench/
import os
D = os.path.join(ROOT, 'data', 'edge')
HSP = """ Score = {bits} bits (100),  Expect{n} = {ev}, Method: Compositional matrix adjust.
 Identities = 10/20 (50%)

Query  {qs}  AAAA  {qe}
            AAAA
Sbjct  {hs}  AAAA  {he}

"""
def hsp(bits, ev, qs, qe, hs, he, n=''):
    return HSP.format(bits=bits, ev=ev, qs=qs, qe=qe, hs=hs, he=he, n=n)
cases = {
 'empty': '',
 'header_only': 'BLASTP 2.16.0+\n\nDatabase: x\n',
 'query_no_hits': 'Query= WP_1.1 lonely\n\nLength=100\n\n***** No hits found *****\n',
 'multiline_and_odd': (
   'BLASTP 2.16.0+\n\nQuery= Query_1 WP_9.1 a long\ndescription that wraps\n\nLength=200\n\n'
   '>gnl|BL_ORD_ID|17 WP_77.1 target protein\nwith a wrapped name\nLength=300\n\n'
   + hsp('120.4', 'e-100', 10, 60, 20, 70, '(2)') + hsp('99.5', '2e-40', 15, 65, 22, 72)   # overlapping -> merged
   + hsp('45.0', '3.5', 150, 190, 200, 240)                                             # evalue > 1
   + '>WP_88.1\nLength=50\n\n' + hsp('30.0', '0.0', 5, 1, 9, 3)                            # reversed coords, zero evalue
   + '>WP_noHSP.1 hit with no hsp\nLength=10\n\n'),
 'region_and_repeats': (   # region names; the same query twice, as PSI-BLAST rounds give
   'Query= seqA/101-300 domain region\n\nLength=200\n\n>WP_5.1 x\nLength=80\n\n' + hsp('50.0', '1e-09', 1, 50, 1, 50)
   + 'Query= seqA/101-300 domain region\n\nLength=200\n\n>WP_5.1 x\nLength=80\n\n' + hsp('60.0', '1e-12', 5, 55, 3, 52)
   + 'Query= seqB\n\nLength=40\n\n>WP_6.1 y\nLength=0\n\n' + hsp('12.0', '20', 1, 10, 1, 10)   # E-value 20: dropped by evalue=10
   + hsp('14.0', '1e-05', 20, 30, 1, 11)),                                                         # hit length 0: hit_coverage NA
}
cases['crlf'] = cases['multiline_and_odd'].replace('\n', '\r\n')
os.makedirs(D, exist_ok=True)
for name, text in cases.items():
    open(f'{D}/{name}.txt', 'w', newline='').write(text)
print(sorted(cases))
