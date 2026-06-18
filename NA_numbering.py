#!/usr/bin/env python3
"""NA numbering scheme conversions with support for 'all' sites.
Outputs a structured CSV alignment matrix.
"""

import os
import tempfile
import sys
import subprocess
import csv
import argparse

def Align(headers_seqs, progpath, program='PROBCONS', musclegapopen=None):
    if not (isinstance(headers_seqs, list) and len(headers_seqs) >= 2):
        raise ValueError('header_seqs does not specify a list with at least two entries.')
    if not os.path.isdir(progpath):
        raise ValueError("Cannot find directory {}.".format(progpath))
    if program == 'PROBCONS':
        exe = os.path.abspath(os.path.join(progpath, "probcons"))
    elif program == 'MUSCLE':
        exe = os.path.abspath(os.path.join(progpath, "muscle"))
    else:
        raise ValueError("Invalid value of {} for 'program'.".format(str(program)))
    if not os.path.isfile(exe):
        raise IOError("Cannot find executable at {}.".format(exe))
    currdir = os.getcwd()
    tempdir = tempfile.mkdtemp()
    try:
        infile = os.path.join(tempdir, "in.fasta")
        outfile = os.path.join(tempdir, "out.fasta")
        WriteFASTA(headers_seqs, infile)
        if program == 'PROBCONS':
            p = subprocess.Popen("{} {}".format(exe, infile), shell=True,
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            (output, errors) = p.communicate()
            with open(outfile, 'w') as f:
                f.write(output.decode())
        elif program == 'MUSCLE':
            if musclegapopen is not None:
                cmd = "{} -gapopen {} -in {} -out {}".format(exe, musclegapopen, infile, outfile)
            else:
                cmd = "{} -in {} -out {}".format(exe, infile, outfile)
            p = subprocess.Popen(cmd, shell=True,
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            (output, errors) = p.communicate()
        try:
            aligned_headers_seqs = ReadFASTA(outfile)
        except Exception as e:
            sys.stderr.write("Error getting alignment output, error of {}\n".format(errors))
            raise
    finally:
        os.chdir(currdir)
        for f in os.listdir(tempdir):
            os.remove(os.path.join(tempdir, f))
        os.rmdir(tempdir)
    if len(aligned_headers_seqs) != len(headers_seqs):
        raise ValueError("Did not return the correct number of aligned sequences.")
    n = len(aligned_headers_seqs[0][1])
    d = dict(aligned_headers_seqs)
    aligned_headers_seqs = []
    for (head, seq) in headers_seqs:
        try:
            alignedseq = d[head]
        except KeyError:
            raise ValueError("After alignment, the following header is missing: {}".format(head))
        if len(alignedseq) != n:
            with open('errors.temp', 'w') as f:
                f.write(errors.decode() if isinstance(errors, bytes) else str(errors))
            raise ValueError("Aligned sequence {} is not of length {}.".format(alignedseq, n))
        if len(seq) > n:
            with open('errors.temp', 'w') as f:
                f.write(errors.decode() if isinstance(errors, bytes) else str(errors))
            raise ValueError("Unaligned seq {} is longer than aligned length {}.".format(seq, n))
        aligned_headers_seqs.append((head, alignedseq))
    return aligned_headers_seqs


def WriteFASTA(headers_seqs, filename, writable_file=False):
    if writable_file:
        f = filename
    else:
        f = open(filename, 'w')
    for (header, seq) in headers_seqs:
        f.write(">{}\n{}\n".format(header, seq))
    if not writable_file:
        f.close()


def ReadFASTA(fastafile):
    with open(fastafile) as f:
        lines = f.readlines()
    headers_seqs = []
    header = None
    seq = []
    for line in lines:
        if line[0] == '>':
            if (not header) and (not seq):
                pass
            elif header and not seq:
                raise ValueError("Empty sequence for {}".format(header))
            elif seq and not header:
                raise ValueError("File does not begin with header.")
            else:
                seq = ''.join(seq).replace(' ', '')
                headers_seqs.append((header, seq))
            header = line.strip()[1:]
            seq = []
        else:
            seq.append(line.strip())
    if (not header) and (not seq):
        pass
    elif header and not seq:
        raise ValueError("Empty sequence for {}".format(header))
    elif seq and not header:
        raise ValueError("File does not begin with header.")
    else:
        seq = ''.join(seq).replace(' ', '')
        headers_seqs.append((header, seq))
    return headers_seqs


def main():
    
    parser = argparse.ArgumentParser(
        description="NA Numbering Alignment Tool\n"
                    "Converts input NA sequences to standard N1/N2 numbering schemes using multiple sequence alignment.\n"
                    "N1 from H1N1 strain A/California/04/2009.\n"
                    "N2 from H3N2 strain A/Aichi/2/1968.\n"
                    "Outputs a structured CSV file with columns: Input_pos, Input_aa, N1_pos, N1_aa, N2_pos, N2_aa.",
        formatter_class=argparse.RawTextHelpFormatter,
        epilog="""
INPUT FILE FORMAT (Must contain exactly 3 lines):
-------------------------------------------------
Line 1: aligner path    -> e.g., probconspath /path/to/bin  OR  musclepath /path/to/bin
Line 2: input sequence  -> e.g., na_sequence MNP...
Line 3: sites to output -> e.g., sites all  OR  sites 1 5 10 15

EXAMPLE USAGE:
--------------
  python NA_numbering.py PR8.txt
  python NA_numbering.py --help
        """
    )
    
    parser.add_argument(
        "infile",
        help="Path to the input configuration text file (e.g., PR8.txt)"
    )

    args = parser.parse_args()
    infile = args.infile

    print("\nBeginning execution of NA_numbering.py script.", file=sys.stderr)
    print("Reading input from {}".format(infile), file=sys.stderr)
    
    if not os.path.isfile(infile):
        raise IOError("Cannot find infile {} in the current directory.".format(infile))
    
    
    protein_name = os.path.splitext(os.path.basename(infile))[0]

    with open(infile) as f:
        raw_lines = [line.strip() for line in f if line.strip()]
    lines = [line.split(None, 1) for line in raw_lines]
    if len(lines) != 3:
        raise IOError("Failed to find exactly three non-empty lines in infile. Please check format using --help.")

    # First line: aligner path
    if lines[0][0] == 'probconspath' and len(lines[0]) == 2:
        alignerpath = lines[0][1].strip()
        if not os.path.isdir(alignerpath):
            raise IOError("The directory {} specified by probconspath does not exist.".format(alignerpath))
        prog = 'PROBCONS'
    elif lines[0][0] == 'musclepath' and len(lines[0]) == 2:
        alignerpath = lines[0][1].strip()
        if not os.path.isdir(alignerpath):
            raise IOError("The directory {} specified by musclepath does not exist.".format(alignerpath))
        prog = 'MUSCLE'
    else:
        raise IOError("First line does not specify probconspath or musclepath")

    # Second line: input sequence
    if lines[1][0] in ('na_sequence', 'ha_sequence') and len(lines[1]) == 2:
        input_sequence = lines[1][1].strip().upper()
    else:
        raise IOError("Second line does not specify na_sequence or ha_sequence")

    # Third line: sites or 'all'
    if lines[2][0] != 'sites' or len(lines[2]) != 2:
        raise IOError("Third line does not specify sites")
    sites_token = lines[2][1].strip()
    if sites_token.lower() == 'all':
        sites = list(range(1, len(input_sequence) + 1))
        output_all = True
    else:
        try:
            sites = [int(x) for x in sites_token.split()]
        except ValueError:
            raise ValueError("sites does not specify valid integer site numbers or 'all'.")
        output_all = False

    # Reference sequences (N1 and N2)
    seq_n1 = ("MNPNQKIITIGSVCMTIGMANLILQIGNIISIWISHSIQLGNQNQIETCNQSVITYENNTWVNQTYVNISNTNFA"
              "AGQSVVSVKLAGNSSLCPVSGWAIYSKDNSVRIGSKGDVFVIREPFISCSPLECRTFFLTQGALLNDKHSNGTI"
              "KDRSPYRTLMSCPIGEVPSPYNSRFESVAWSASACHDGINWLTIGISGPDNGAVAVLKYNGIITDTIKSWRNNI"
              "LRTQESECACVNGSCFTVMTDGPSNGQASYKIFRIEKGKIVKSVEMNAPNYHYEECSCYPDSSEITCVCRDNW"
              "HGSNRPWVSFNQNLEYQIGYICSGIFGDNPRPNDKTGSCGPVSSNGANGVKGFSFKYGNGVWIGRTKSISSRN"
              "GFEMIWDPNGWTGTDNNFSIKQDIVGINEWSGYSGSFVQHPELTGLDCIRPCFWVELIRGRPKENTIWTSGSS"
              "ISFCGVNSDTVGWSWPDGAELPFTIDK")

    seq_n2 = ("MNPNQKIITIGSVSLTIATVCFLMQIAILVTTVTLHFKQYECDSPASNQVMPCEPIIIERNITEIVYLNNTTIE"
              "KEICPKVVEYRNWSKPQCQITGFAPFSKDNSIRLSAGGDIWVTREPYVSCDHGKCYQFALGQGTTLDNKHSND"
              "TIHDRIPHRTLLMNELGVPFHLGTRQVCIAWSSSSCHDGKAWLHVCITGDDKNATASFIYDGRLVDSIGSWSQ"
              "NILRTQESECVCINGTCTVVMTDGSASGRADTRILFIEEGKIVHISPLSGSAQHVEECSCYPRYPGVRCICRD"
              "NWKGSNRPVVDINMEDYSIDSSYVCSGLVGDTPRNDDRSSNSNCRNPNNERGNQGVKGWAFDNGDDVWMGRTI"
              "SKDLRSGYETFKVIGGWSTPNSKSQINRQVIVDSDNRSGYSGIFSVEGKSCINRCFYVELIRGRKQETRVWWT"
              "SNSIVVFCGTSGTYGTGSWPDGANINFMPI")

    
    print("Making {} multiple sequence alignment...".format(prog), file=sys.stderr)
    headers_seqs = [('seq', input_sequence), ('N1', seq_n1), ('N2', seq_n2)]
    aligned_headers_seqs = Align(headers_seqs, alignerpath, prog)
    print("Alignment complete.\n", file=sys.stderr)

    d_aln = dict(aligned_headers_seqs)
    aln_seq = d_aln['seq']
    aln_n1 = d_aln['N1']
    aln_n2 = d_aln['N2']

    
    out_csv = f"{protein_name}_NA_numbering.csv"
    print(f"Writing CSV results to {out_csv}...", file=sys.stderr)

    with open(out_csv, 'w', newline='', encoding='utf-8') as csvfile:
        writer = csv.writer(csvfile)
        
        writer.writerow(['Input_pos', 'Input_aa', 'N1_pos', 'N1_aa', 'N2_pos', 'N2_aa'])

        pos_seq = 0
        pos_n1 = 0
        pos_n2 = 0

       
        for i in range(len(aln_seq)):
            aa_seq = aln_seq[i]
            aa_n1 = aln_n1[i]
            aa_n2 = aln_n2[i]

         
            if aa_seq != '-':
                pos_seq += 1
                p_seq = str(pos_seq)
            else:
                p_seq = '-'

            if aa_n1 != '-':
                pos_n1 += 1
                p_n1 = str(pos_n1)
            else:
                p_n1 = '-'

            if aa_n2 != '-':
                pos_n2 += 1
                p_n2 = str(pos_n2)
            else:
                p_n2 = '-'

            
            if not output_all:
                if p_seq == '-' or int(p_seq) not in sites:
                    continue

            
            writer.writerow([p_seq, aa_seq, p_n1, aa_n1, p_n2, aa_n2])

    print(f"Script complete. Output correctly saved to: {out_csv}", file=sys.stderr)

if __name__ == "__main__":
    main()