"""Python Codon Usage Comparison Tool (PyCUCT)"""
import argparse
import re
import sys
from matplotlib import pyplot as plt

# Define non-python files the program relies on
CUT = "codon_usage_table.txt"
DTT = "dna_translation_table.txt"

# Groupings of amino acids
aa_groups = {
    "non-polar": ["A", "V", "I", "L", "M", "F", "W"],
    "polar": ["S", "T", "N", "Q", "Y"],
    "basic": ["H", "K", "R"],
    "acidic": ["D", "E"],
    "special": ["G", "P", "C"],
    "stop": ["*"]
}

# Truncation for titles in output file
TRUNC = 10


def main():
    """Main program flow"""
    # Parse the command line arguments
    parser = argparse.ArgumentParser(
        description="This program compares the frequency of amino acids and codon-usage for "
                    "user-provided codon usage table(s) against common expression hosts "
                    "E. coli, S. cerevisiae, and P. pastorius."

    )
    parser.add_argument(
        "file",
        metavar="file",
        help="Codon usage table(s) in format found at 'kazusa.or.jp/codon/'; "
        "optional header '> organism name' (required for multiple tables) and '# comments'",
        type=str
    )
    args = parser.parse_args()

    # Initialise the program
    host_cf = load_codon_frequency(CUT)
    codon_translation = load_dna_translation(DTT)
    aa_reverse_translation = reverse_translation(codon_translation)
    user_cf = load_codon_frequency(args.file)

    # Calculate amino acid frequencies for each organism
    host_aaf = aa_frequency(host_cf, aa_reverse_translation)
    user_aaf = aa_frequency(user_cf, aa_reverse_translation)

    # Calculate relative codon frequencies per amino acid for each organism
    host_rcf = relative_codon_frequency(host_cf, aa_reverse_translation, host_aaf)
    user_rcf = relative_codon_frequency(user_cf, aa_reverse_translation, user_aaf)

    # For each user-provided organism, calculate the differences in codon and aa frequencies
    excess_aaf = calc_excess(user_aaf, host_aaf)
    excess_rcf = calc_excess(user_rcf, host_rcf)

    # Prepare Figures for each organism pair with amino acid and condon usage in two subplots
    for user_organism in excess_aaf:
        for host_organism in excess_aaf[user_organism]:
            fig, ax = make_figure(
                excess_aaf[user_organism][host_organism],
                excess_rcf[user_organism][host_organism]
            )
            fig.suptitle(f"'{user_organism}' vs '{host_organism}'",
                         fontsize=13,
                         fontweight="semibold")
            # Save the figure
            fig.savefig(f"{user_organism[:TRUNC]} vs {host_organism[:TRUNC]}.svg",
                        transparent=True,
                        bbox_inches="tight")


def aa_frequency(cf: dict, aa_rt: dict) -> dict:
    """Given an {organism: {codon: frequency}} dictionary, and an {aa: [codons]} dictionary,
    calculate the frequency of each aa (in per 1000) for each organism and
    return {organism: {aa: frequency}} dictionary.
    No error is raised if cf is not in per 1000, but output will be wrong.
    TypeError/KeyError only raised in some cases if input is not correct."""

    aaf: dict = {}
    for org in cf:
        aaf[org] = {}
        for aa in aa_rt:
            caaf = 0
            for codon in aa_rt[aa]:
                caaf += cf[org][codon]
            aaf[org][aa] = caaf
    return aaf


def calc_excess(a: dict, b: dict) -> dict:
    """Calculates excess in amino acid frequency or relative codon frequency, for each organism-pair.
    Expects input to be of form {organism: {aa: frequency}} or {organism: {aa: {codon: frequency}}}.
    Expects frequencies in per 1000 (no error will be raised). Excess is defined as (a - b) / (a + b).
    Attempting to calculate difference between different formats will raise TypeError/KeyError.
    except for any amino acids and/or codons in b but not in a, which will be skipped.
    Return a dictionary of {org_a: {org_b: {aa: excess or {codon: excess}}}}, with excess in %."""

    diff: dict = {}
    for org_a in a:
        diff[org_a] = {}
        for org_b in b:
            diff[org_a][org_b] = {}
            for aa in a[org_a]:
                # Check if rcf or aaf
                try:
                    diff[org_a][org_b][aa] = {}
                    for codon in a[org_a][aa]:
                        try:
                            diff[org_a][org_b][aa][codon] = ((a[org_a][aa][codon]
                                                              - b[org_b][aa][codon])
                                                            / (a[org_a][aa][codon]
                                                               + b[org_b][aa][codon]) * 100)
                        except ZeroDivisionError:
                            diff[org_a][org_b][aa][codon] = 0
                except TypeError:
                    try:
                        diff[org_a][org_b][aa] = ((a[org_a][aa] - b[org_b][aa])
                                                / (a[org_a][aa] + b[org_b][aa]) * 100)
                    except ZeroDivisionError:
                        diff[org_a][org_b][aa] = 0
    return diff


def load_codon_frequency(file: str) -> dict:
    """Open a (RNA or DNA) codon usage file, and load the codon frequencies into a (DNA)
    {organism: {codon: frequency}} dictionary. Expects codon frequency data in per 1000."""

    # Load file
    try:
        with open(file) as f:
            cut = f.readlines()
    except OSError:
        sys.exit(f"Could not load '{file}'")

    # Process each organism's codon usage table
    cf: dict = {}
    organism = "Unknown"
    for row in cut:
        # Ignore comments and blank rows
        if row.startswith("#") or row.isspace():
            continue
        # Next organism
        if row.startswith(">"):
            organism = row.removeprefix(">").strip()
        # Part of the actual codon table
        else:
            # Add new organism to dictionary
            if organism not in cf:
                cf[organism] = {}
            # Read codon + frequency pairs in each row
            codons = re.findall(r"[ATUCG]{3}[ \d][ \d]\d\.\d", row, flags=re.IGNORECASE)
            for codon in codons:
                # Change from RNA to DNA
                codon = codon.replace("U", "T")
                cf[organism][codon[0:3]] = float(codon[-5:].strip())

    # Santity check, each organism has 64 codons:
    for organism in cf:
        if len(cf[organism]) != 64:
            sys.exit(f"'{file}' is not formated correctly. {organism} appears to have {len(cf[organism])} codons.")

    # Santity check, each organism frequencies add up to 1000:
    for organism in cf:
        if round(sum(cf[organism].values())) != 1000:
            sys.exit(f"'{file}' is not formated correctly. {organism}'s codon frequencies do not add up to 1000.")

    return cf


def load_dna_translation(file: str) -> dict:
    """Open file containing a (RNA or DNA) codon translation table, 
    and load into a {codon: aa} dictionary, convert to DNA."""

    # Load file
    try:
        with open(file) as f:
            ctt = f.readlines()
    except OSError:
        sys.exit(f"Could not load '{file}'")

    # Create the translation dictionary
    translation = {}
    for row in ctt:
        # Ignore comments and blank rows
        if row.startswith("#") or row.isspace():
            continue

        # Read the codon + amino acid pairs in each row
        codons = re.findall(r"[ATUCG]{3}  [ACDEFGHIKLMNPQRSTWVY*]", row)
        for codon in codons:
            # Change from RNA to DNA
            codon = codon.replace("U", "T")
            translation[codon[0:3]] = codon[-1]

    # Santity check, 64 codons:
    if len(translation) != 64:
        sys.exit(f"'{file}' is not formated correctly. {len(translation)} codon translations found.")

    return translation


def make_figure(*args: dict) -> tuple:
    """Returns a matplotlib stem figure of n input dictionaries.
    The input dictionaries are expected to be formated {aa: excess} or {aa: {codon: excess}}.
    Excess is expected in %."""

    # Initialize the figure with as many vertical subfigures as arguments
    fig, axs = plt.subplots(len(args), 1, layout="constrained", figsize=(17, 5 * len(args)))

    # Sorted list of amino acids
    x_cat = []
    for lst in list(aa_groups.values()):
        x_cat.extend(lst)

    for i, arg in enumerate(args):

        # If plotting only one data set
        try:
            ax = axs[i]
        except TypeError:
            ax = axs

        # Format so it is plottable, sorted by amino acid categories
        x = []
        y = []
        cpa = []
        for aa in x_cat:
            try:
                # If there are codon excesses; add number of codons for current aa
                cpa.append(len(arg[aa]))
            except TypeError:
                # Amino acid excesses
                x.append(aa)
                y.append(arg[aa])
            else:
                # Codon excesses
                for codon in arg[aa]:
                    x.append(codon)
                    y.append(arg[aa][codon])

        # Set up the figure
        ax.stem(x, y, basefmt="#E2D3E9", linefmt="#9D64B8")
        ax.set_title("Amino Acid Frequency Excess")
        ax.set_ylabel("Excess (%)", fontsize=12)
        ax.set_xlabel("amino acids", fontsize=12)
        ax.tick_params(labelsize=11)

        # Set up axis ranges
        ax.set_xlim(-0.2, 20.2)
        ax.set_ylim(-105, 105)

        # If plotting codon excesses
        if x_cat != x:
            sec = ax.secondary_xaxis(location=0)

            # Calculate the position of aa labels and dividers
            cat_pos = []
            dividers = [-0.5]
            pos = 0
            for c in cpa:
                cat_pos.append(pos + (c - 1) / 2)
                dividers.append(pos + c - 0.5)
                pos += c

            # Add thee newlines to each x_cat entry and add to plot
            sec.set_xticks(cat_pos, labels=["\n\n\n" + aa for aa in x_cat], size=11)
            sec.tick_params('x', length=0)
            ax.tick_params('x', labelrotation=90)

            # Add the dividers
            div = ax.secondary_xaxis(location=0)
            div.set_xticks(dividers, labels=[])
            div.tick_params('x', length=60)

            # Update x-axis range and title, and plot title
            ax.set_xlim(-0.5, 63.5)
            ax.set_title("Codon Usage (Normalized per Amino Acid) Excess")
            ax.set_xlabel("\n\ncodons, categorized by amino acid", fontsize=12)

    return fig, axs


def relative_codon_frequency(cf: dict, aa_rt: dict, aaf: dict) -> dict:
    """Given an {organism: {codon: frequency}} dictionary, an {aa: [codons]} dictionary, and
    an {organism: {aa: frequency}} dictionary, calculates the relative frequency of each codon
    for each organism (normalized per amino acid; in per 1000. 
    Returns an {organism: {aa: {codon: frequency}}} dictionary.
    No error is raised if cf&aaf are not self consistent (same units), but output will be wrong.
    TypeError/KeyError only raised in some cases if input is not correct."""

    rcf: dict = {}
    for org in cf:
        rcf[org] = {}
        for aa in aa_rt:
            rcf[org][aa] = {}
            for codon in aa_rt[aa]:
                try:
                    rcf[org][aa][codon] = cf[org][codon] / aaf[org][aa] * 1000
                except ZeroDivisionError:
                    rcf[org][aa][codon] = 0
    return rcf


def reverse_translation(codons: dict) -> dict:
    """Given a {codon: aa} translation dictionary,
    returns an {aa: [codons]} reverse translation dictionary.
    Raises TypeError if not passed a dictioary, with non-hashable values"""

    aas = {}
    for codon in codons:
        if codons[codon] not in aas:
            aas[codons[codon]] = [codon]
        else:
            aas[codons[codon]].append(codon)
    return aas


if __name__ == "__main__":
    main()
