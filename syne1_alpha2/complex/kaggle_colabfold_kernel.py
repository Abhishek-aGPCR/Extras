#!/usr/bin/env python3
"""Kaggle GPU kernel: AKAP6(585-1187) x nesprin-1a2(1-450) heterodimer via ColabFold.

usegalaxy.eu's AlphaFold reference data is broken (AF2-multimer: missing pdb_seqres template DB;
ColabFold: corrupt tarball), so Part 5 structure prediction runs here on a Kaggle GPU. localcolabfold
is self-contained (its own conda jax/cuda) so it sidesteps Kaggle image drift. Chain A = nesprin-1a2
N-term (1-450), chain B = AKAP6 585-1187. MSA via the ColabFold server (needs Internet ON).
Outputs ranked PDBs + PAE + pLDDT/ipTM scores to /kaggle/working/out.
"""
import os, subprocess, time, json, glob

WORK = "/kaggle/working"
os.chdir(WORK)
print("=== GPU ==="); subprocess.run("nvidia-smi", shell=True)

# --- validated construct sequences (from complex/constructs/*.fasta) ---
NESPRIN = ("MVVAEDLSALRMAEDSCVDADLPDCNCDVTRVKKLKETLVAVQQLDKNMSSLRTWLAHIESELAKPIVYDSCNSEEIQRKLNEQ"
           "QELQRDIEKHSTGVASVLNLCEVLLHDCDACATDAECDSIQQATRNLDRRWRNICAMSMERRLKIEETWRLWQKFLDDYSRFEDW"
           "LKSSERTAAFPSSSGVIYTVAKEELKKFEAFQRQVHECLTQLELINKQYRRLARENRTDSACSLKQMVHEGNQRWDNLQKRVTSI"
           "LRRLKHFIGQREEFETARDSILVWLTEMDLQLTNIEHFSECDVQAKIKQLKAFQQEISLNHNKIEQIIAQGEQLIEKSEPLDAAI"
           "IEEELDELRRYCQEVFGRVERYHKKLIRLPLPDDEHDLSDRELELEDSAALSDLHWHDRSADSLLSPQPSSNLSLSLAQPLRSER"
           "SGRDTPASVDSIPLEWDHDYDLSRDL")
AKAP6 = ("SVGSDNIMSPVPLLSKHKSKKGQASSPSHVTRNGEVVEAWYGSDEYLALPSHLKQTEVLALKLENLTKLLPQKPRGETIQNIDDW"
         "ELSEMNSDSEIYPTYHVKKKHTRLGRVSPSSSSDIASSLGESIESGPLSDILSDEESSMPLAGMKKYADEKSERASSSEKNESHS"
         "ATKSALIQKLMQDIQHQDNYEAIWEKIEGFVNKLDEFIQWLNEAMETTENWTPPKAEMDDLKLYLETHLSFKLNVDSHCALKEAV"
         "EEEGHQLLELIASHKAGLKDMLRMIASQWKELQRQIKRQHSWILRALDTIKAEILATDVSVEDEEGTGSPKAEVQLCYLEAQRDA"
         "VEQMSLKLYSEQYTSSSKRKEEFADMSKVHSVGSNGLLDFDSEYQELWDWLIDMESLVMDSHDLMMSEEQQQHLYKRYSVEMSIR"
         "HLKKTELLSKVEALKKGGVLLPNDLLEKVDSINEKWELLGKTLGEKIQDTMAGHSGSSPRDLLSPESGSLVRQLEVRIKELKGWL"
         "RDTELFIFNSCLRQEKEGTMNTEKQLQYFKSLCREIKQRRRGVASILRLCQHLLDDRETCNLNADHQPMQLIIVNLERRWEAIVM"
         "QAVQWQTR")
assert len(NESPRIN) == 450 and len(AKAP6) == 603, (len(NESPRIN), len(AKAP6))
with open("complex.fasta", "w") as f:
    f.write(f">akap6_nesprin_1a2\n{NESPRIN}:{AKAP6}\n")   # ':' => multimer; chA nesprin, chB akap6
print("wrote complex.fasta  (chainA nesprin 1-450, chainB akap6 585-1187)")

# --- install localcolabfold (self-contained conda) ---
t0 = time.time()
subprocess.run("wget -q https://raw.githubusercontent.com/YoshitakaMo/localcolabfold/main/"
               "install_colabbatch_linux.sh -O install_colabbatch_linux.sh", shell=True, check=True)
subprocess.run("bash install_colabbatch_linux.sh", shell=True, check=True)
print(f"[install] localcolabfold in {(time.time()-t0)/60:.1f} min")

CBF = glob.glob("/kaggle/working/localcolabfold/colabfold-conda/bin/colabfold_batch")
assert CBF, "colabfold_batch not found after install"
cbf = CBF[0]

# --- predict ---
t0 = time.time()
cmd = f"{cbf} --num-models 5 --num-recycle 3 complex.fasta out"
print("[run]", cmd)
rc = subprocess.run(cmd, shell=True)
print(f"[predict] rc={rc.returncode} in {(time.time()-t0)/60:.1f} min")

subprocess.run("ls -la out", shell=True)
# --- summarize top-ranked scores ---
best = sorted(glob.glob("out/*scores_rank_001*.json"))
if best:
    d = json.load(open(best[0]))
    summ = {k: (round(float(sum(v)/len(v)), 2) if isinstance(v, list) else round(float(v), 4))
            for k, v in d.items() if k in ("ptm", "iptm", "plddt", "max_pae")}
    print("TOP-RANK SCORES:", json.dumps(summ))
    json.dump(summ, open("out/TOP_SUMMARY.json", "w"))
else:
    print("no scores json found — check logs above")
