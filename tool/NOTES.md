# Strandline: diploid SNVs and short indels

This is an original, standalone CPU caller. The submitted directory contains its Python input driver, C++17 calling core, build script, executable entry point, and these notes. Runtime uses Python's standard library and the C++ standard library. No bioinformatics library, external caller, downloaded model, known-variant resource, GPU, or network access is needed.

## Build and run

```sh
variantcaller/build.sh
variantcaller/run.sh reads.bam ref.fa out.vcf 8
```

`build.sh` compiles `caller.cpp` into `caller.so` in its own directory. A fresh `run.sh` also builds the library if it is absent. The submission contains source, not a prebuilt binary. Script locations are resolved independently of the invocation directory; input and output paths retain their normal meaning. The caller accepts the requested positive worker count and starts no nested computational threads.

## Input and execution

The driver reads chr20 from FASTA and finds its reference ID in the BAM dictionary. It reads the first `PL` field on an `@RG` line, defaulting to Illumina when none is present. `PACBIO` selects HiFi and `ONT` selects Nanopore. Neither reference ID, read length, number of contigs, nor read-name contents are assumed. Names are used only to identify fragments and overlapping alignment pieces.

A BAI reader merges the virtual-offset chunks overlapping each 500 kb interval, with 1,500 bases of padding. Python's `zlib` decompresses BGZF members. Records crossing block boundaries are reassembled before being passed to C++ in batches. Workers share the reference through `fork`; each owns its reads, pileups, and candidates. Long reads overlapping an interval are found through the index, including reads beginning far before it. Local likelihood calculations extract bounded query segments, never align an entire 500 kb read to a local haplotype.

The BAM decoder handles packed bases, qualities, auxiliary fields, all reference-consuming CIGAR operations, soft and hard clips, and extended `CG:B:I` CIGARs. Unmapped, secondary, duplicate, and QC-failed records are excluded. Supplementary long-read pieces are retained at sufficient mapping quality; fragment-level likelihood handling prevents their overlapping evidence being counted repeatedly. Mapping qualities below 3 are excluded. Remaining mapping uncertainty is incorporated into likelihoods. Discordant Illumina pairs receive a mapping-quality cap.

## Candidates and local haplotypes

Base-quality-filtered pileups propose SNVs. Bases close to alignment ends and substantial soft clips are excluded. For Illumina, excess mismatches that are not supported by the population of reads provide an additional per-read SNP error allowance. This avoids treating an isolated high base-quality observation on an otherwise noisy read as certain.

CIGAR insertions and deletions up to 200 bases propose indels. They are trimmed and left-normalized against the input reference. Candidate generation admits a single strong indel observation at low coverage, but ordinary calls require at least two informative fragments. No genomic coordinates or variant identities are used as calling rules.

Illumina reads with clustered, informative soft clips undergo a bounded affine-gap realignment against nearby reference sequence. Low-complexity clipped tails, poorly anchored results, and excessively mismatching alignments are rejected. Accepted alignments contribute candidate indels and update the read's aligned segments and pileup. This recovers events represented primarily by clipping without requiring a gap already present in several input CIGARs.

For an isolated indel, reference and alternate haplotypes extend past all sequence-equivalent placements in the repeat. Quality-weighted affine-gap semiglobal alignment compares reads with those haplotypes. Reads ending within a repeat often have indistinguishable scores and contribute little or no evidence about repeat length.

Nearby indels and SNPs are evaluated jointly. Small candidate sets are enumerated. Larger sets use read-supported allele combinations and bounded merging of compatible, partially observed read haplotypes. At most 64 candidates and 64 distinct haplotype sequences are considered in a region. Regions and query lengths are bounded; difficult cases outside those bounds retain the simpler candidate genotyping path. High-depth regions use a deterministic fragment-name sample for joint haplotype evaluation.

The two selected haplotype sequences are aligned back to the reference and decomposed into normalized variants. This avoids emitting several competing gap placements for one event, and can replace alignment-induced SNP clusters with their indel representation. SNP pileup calls are replaced only when the selected local haplotypes contain an indel. For ONT, SNP pileup genotypes are retained while local haplotypes handle indels.

## Genotypes and filtering

The ordinary genotype model evaluates diploid allele pairs with base-quality errors, mapping uncertainty, and residual error floors. Reference observations have a modest additional allowance under a homozygous alternate SNP model. Nearby haplotypes use likelihoods from the whole local sequence, with fragment evidence capped to avoid extreme confidence from overlapping mates. Alleles at the same multiallelic locus share a locus prior instead of incurring two independent novel-site penalties.

Output requires non-reference genotype evidence, separation from competing genotypes, alternate support, and a minimum informative allele fraction. Strong strand imbalance can reject a call. Quality thresholds are lower at small informative depths; there is no fixed 35x-derived minimum depth. HiFi and ONT have distinct residual error parameters, and HiFi repeat regions receive a larger indel-error allowance than non-repetitive sequence.

The output is sorted, plain VCF 4.2 with one sample and only chr20. Every emitted REF is checked against the in-memory reference. FORMAT begins with GT and also contains GQ, informative DP, and AD. Accepted variants are PASS. If no variant is emitted, a filtered 0/0 reference record supplies the required nonempty VCF without adding a scored variant.

## ONT homopolymer model

Fixed gap-error rates are inadequate for ONT homopolymers. The caller obtains observed run lengths from reads whose aligned bases anchor both sides of each reference run. Non-homopolymer sequence inserted into the interval is excluded from this calibration. Duplicate fragment observations are removed.

Short-run error histograms are estimated from the input, grouping A/T and C/G contexts. For longer runs, a robust estimate of within-locus variance and the short-run insertion/deletion asymmetry parameterize a length-dependent insertion/deletion distribution. This reduces contamination from the high polymorphism rate of long reference homopolymers. Candidate lengths are evaluated as diploid mixtures, with a smooth length-dependent polymorphism prior. Zero-length alleles and lengths suggested by substantial observed support are considered as well.

Nearby balanced, high-quality heterozygous SNPs can assign long reads to two local parental groups. The run-length genotype likelihood marginalizes over both phase orientations and allows phase errors. Unassigned reads retain an ordinary mixture likelihood. The same assignments improve the within-locus variance estimate. General ONT indel haplotypes also use run-aware sequence alignment with these calibrated length emissions and transitions for repeat-interrupting errors.

All of this calibration uses the supplied reads and reference during the timed run. It does not read truth, annotations, regions, or pretrained weights.

## Validation and limits

The supplied scorer's `validate_vcf` passed on the development and synthetic outputs. A fresh copy containing only the five submitted source/script/documentation files built and ran successfully from `/` with absolute input paths. Removing PL from the development BAM produced identical output to explicit Illumina. One-worker and eight-worker outputs were identical. AddressSanitizer and UndefinedBehaviorSanitizer passed on the development BAM, dense/long-indel cases, a BAM with a 500,000-base read and 100,000 CIGAR operations, and the ONT simulation. The extended-CIGAR test also includes supplementary and duplicate records.

The development proxy normalizes individual alleles, decomposes equal-length multi-base substitutions, and compares alternate dosage inside `confident.bed`. It is not the official hap.py/vcfeval score. The final results were:

| Input | SNP F1 proxy | Indel F1 proxy | Mean | One observed wall time |
|---|---:|---:|---:|---:|
| Supplied 35x Illumina mini | 1.000000 | 1.000000 | 1.000000 | 2.37 s |
| Same mini, fragment subsample near 10x | 0.967620 | 0.941667 | 0.954644 | 0.85 s |
| Synthetic 35x HiFi-like reads | 1.000000 | 1.000000 | 1.000000 | 2.86 s |
| Synthetic 35x ONT-like reads | 1.000000 | 0.940695 | 0.970348 | 3.13 s |

The supplied mini comparison contains 1,356 SNP alleles and 250 indel alleles under this proxy. The synthetic long reads were generated from the development haplotypes with substitutions and context-dependent insertion/deletion errors. They exercise the implementation and model behavior; they do not establish accuracy on real long-read data. The reported times are mini-window measurements, not whole-chromosome forecasts.

A separate clipping test replaced 1,504 gapped alignments with clipped alignments. Recovery restored all development SNP and indel alleles in the proxy. Dense synthetic clusters tested read-haplotype merging; an apparent exact-record discrepancy was verified to reconstruct both expected haplotype sequences. Synthetic long insertions/deletions also exposed limits of recovery when only short clipped fragments support an event. Repeats longer than informative read spans, missing candidate sequences, very large candidate regions, and difficult mapping remain limitations. There is no full de novo assembly or structural-variant caller.

Only the supplied development truth was used for tuning and local evaluation. The submitted calling code has no development input paths or variant lists. Development-only scripts and temporary outputs are outside `variantcaller/`; they are not runtime dependencies.

## Research reference

The BAM/BGZF/BAI field definitions were checked against the official [SAM v1 specification](https://samtools.github.io/hts-specs/SAMv1.pdf). The caller and input reader were written for this task. No existing caller or library implementation was copied, linked, or invoked.

## Development commands

The following are the build, run, self-score, and diagnostic commands executed from the writable work directory. `evaluate.py` imports the supplied `../score.py` only for its reference reader and VCF validator, then performs the proxy comparison. The intermediate names identify development revisions, not extra runtime inputs. The library was rebuilt after C++ changes.

```sh
cat ../TASK.md
cat ../score.py
cat ../dev/mini/ref.fa.fai
chmod +x variantcaller/build.sh variantcaller/run.sh
variantcaller/build.sh
python3 bam_utils.py ../dev/mini/reads.bam mini10.bam 0.2857142857
python3 inspect_reads.py 10378933 35 > complex_reads.txt
python3 inspect_reads.py 10218440 4
python3 inspect_reads.py 10933314 12 | head -n 65
python3 simulate_long.py PACBIO synthetic_hifi.bam
python3 simulate_long.py ONT synthetic_ont.bam
python3 clip_test.py
python3 synthetic_cases.py
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa baseline.vcf 8
python3 evaluate.py baseline.vcf --details > baseline.eval.txt
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa realign1.vcf 8
python3 evaluate.py realign1.vcf --details > realign1.eval.txt
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa clusters1.vcf 8
python3 evaluate.py clusters1.vcf --details > clusters1.eval.txt
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa clusters2.vcf 8
python3 evaluate.py clusters2.vcf --details > clusters2.eval.txt
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa clusters3.vcf 8
python3 evaluate.py clusters3.vcf --details > clusters3.eval.txt
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa clusters4.vcf 8
python3 evaluate.py clusters4.vcf --details > clusters4.eval.txt
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa calibrated1.vcf 8
python3 evaluate.py calibrated1.vcf --details > calibrated1.eval.txt
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa rescue1.vcf 8
python3 evaluate.py rescue1.vcf --details > rescue1.eval.txt
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa rescue2.vcf 8
python3 evaluate.py rescue2.vcf --details > rescue2.eval.txt
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa rescue3.vcf 8
python3 evaluate.py rescue3.vcf --details > rescue3.eval.txt
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa recal1.vcf 8
python3 evaluate.py recal1.vcf --details > recal1.eval.txt
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa assembled1.vcf 8
python3 evaluate.py assembled1.vcf --details > assembled1.eval.txt
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa anchored1.vcf 8
python3 evaluate.py anchored1.vcf --details > anchored1.eval.txt
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa final_dev.vcf 8
python3 evaluate.py final_dev.vcf --details > final_dev.eval.txt
variantcaller/run.sh mini10.bam ../dev/mini/ref.fa clusters1_10.vcf 8
python3 evaluate.py clusters1_10.vcf --details > clusters1_10.eval.txt
variantcaller/run.sh mini10.bam ../dev/mini/ref.fa clusters2_10.vcf 8
python3 evaluate.py clusters2_10.vcf --details > clusters2_10.eval.txt
variantcaller/run.sh mini10.bam ../dev/mini/ref.fa clusters3_10.vcf 8
python3 evaluate.py clusters3_10.vcf --details > clusters3_10.eval.txt
variantcaller/run.sh mini10.bam ../dev/mini/ref.fa clusters4_10.vcf 8
python3 evaluate.py clusters4_10.vcf --details > clusters4_10.eval.txt
variantcaller/run.sh mini10.bam ../dev/mini/ref.fa calibrated1_10.vcf 8
python3 evaluate.py calibrated1_10.vcf --details > calibrated1_10.eval.txt
variantcaller/run.sh mini10.bam ../dev/mini/ref.fa rescue1_10.vcf 8
python3 evaluate.py rescue1_10.vcf --details > rescue1_10.eval.txt
variantcaller/run.sh mini10.bam ../dev/mini/ref.fa rescue2_10.vcf 8
python3 evaluate.py rescue2_10.vcf --details > rescue2_10.eval.txt
variantcaller/run.sh mini10.bam ../dev/mini/ref.fa rescue3_10.vcf 8
python3 evaluate.py rescue3_10.vcf --details > rescue3_10.eval.txt
variantcaller/run.sh mini10.bam ../dev/mini/ref.fa recal1_10.vcf 8
python3 evaluate.py recal1_10.vcf --details > recal1_10.eval.txt
variantcaller/run.sh mini10.bam ../dev/mini/ref.fa assembled1_10.vcf 8
python3 evaluate.py assembled1_10.vcf --details > assembled1_10.eval.txt
variantcaller/run.sh mini10.bam ../dev/mini/ref.fa anchored1_10.vcf 8
python3 evaluate.py anchored1_10.vcf --details > anchored1_10.eval.txt
variantcaller/run.sh mini10.bam ../dev/mini/ref.fa final_mini10.vcf 8
python3 evaluate.py final_mini10.vcf --details > final_mini10.eval.txt
variantcaller/run.sh synthetic_hifi.bam ../dev/mini/ref.fa hifi1.vcf 8
python3 evaluate.py hifi1.vcf --details > hifi1.eval.txt
variantcaller/run.sh synthetic_hifi.bam ../dev/mini/ref.fa hifi2.vcf 8
python3 evaluate.py hifi2.vcf --details > hifi2.eval.txt
variantcaller/run.sh synthetic_hifi.bam ../dev/mini/ref.fa hifi3.vcf 8
python3 evaluate.py hifi3.vcf --details > hifi3.eval.txt
variantcaller/run.sh synthetic_hifi.bam ../dev/mini/ref.fa final_hifi.vcf 8
python3 evaluate.py final_hifi.vcf --details > final_hifi.eval.txt
variantcaller/run.sh synthetic_ont.bam ../dev/mini/ref.fa ont1.vcf 8
python3 evaluate.py ont1.vcf --details > ont1.eval.txt
variantcaller/run.sh synthetic_ont.bam ../dev/mini/ref.fa ont2.vcf 8
python3 evaluate.py ont2.vcf --details > ont2.eval.txt
variantcaller/run.sh synthetic_ont.bam ../dev/mini/ref.fa ont5.vcf 8
python3 evaluate.py ont5.vcf --details > ont5.eval.txt
variantcaller/run.sh synthetic_ont.bam ../dev/mini/ref.fa ont6.vcf 8
python3 evaluate.py ont6.vcf --details > ont6.eval.txt
variantcaller/run.sh synthetic_ont.bam ../dev/mini/ref.fa ont7.vcf 8
python3 evaluate.py ont7.vcf --details > ont7.eval.txt
variantcaller/run.sh synthetic_ont.bam ../dev/mini/ref.fa final_ont.vcf 8
python3 evaluate.py final_ont.vcf --details > final_ont.eval.txt
variantcaller/run.sh clipped.bam ../dev/mini/ref.fa clipped_before.vcf 8
python3 evaluate.py clipped_before.vcf --details > clipped_before.eval.txt
variantcaller/run.sh clipped.bam ../dev/mini/ref.fa clipped_after.vcf 8
python3 evaluate.py clipped_after.vcf --details > clipped_after.eval.txt
variantcaller/run.sh clipped.bam ../dev/mini/ref.fa clipped_after3.vcf 8
python3 evaluate.py clipped_after3.vcf --details > clipped_after3.eval.txt
STRANDLINE_DEBUG_HP=1 variantcaller/run.sh synthetic_ont.bam ../dev/mini/ref.fa ont2_debug.vcf 8 2> hp_debug.txt
STRANDLINE_DEBUG_HP=1 variantcaller/run.sh synthetic_ont.bam ../dev/mini/ref.fa ont3.vcf 8 2> hp_debug3.txt
python3 evaluate.py ont3.vcf --details > ont3.eval.txt
STRANDLINE_DEBUG_HP=1 variantcaller/run.sh synthetic_ont.bam ../dev/mini/ref.fa ont4.vcf 8 2> hp_debug4.txt
python3 evaluate.py ont4.vcf --details > ont4.eval.txt
variantcaller/run.sh cases.bam ../dev/mini/ref.fa cases.vcf 8
python3 evaluate.py cases.vcf --truth cases_truth.vcf --bed cases.bed --details > cases.eval.txt
variantcaller/run.sh cases.bam ../dev/mini/ref.fa cases2.vcf 8
python3 evaluate.py cases2.vcf --truth cases_truth.vcf --bed cases.bed --details > cases2.eval.txt
variantcaller/run.sh edge_cases.bam ../dev/mini/ref.fa edge_cases.vcf 8
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa one_thread.vcf 1
cmp one_thread.vcf assembled1.vcf
g++ -std=c++17 -Wall -Wextra -Wpedantic -fsyntax-only variantcaller/caller.cpp
python3 integrity_tests.py > integrity_tests.log 2>&1
```

`integrity_tests.py` rewrote a development BAM without PL, copied only the submitted source files to a temporary directory, built there, compared its output byte-for-byte, and invoked the supplied VCF validator. Its sanitizer build command was:

```sh
g++ -O1 -g -std=c++17 -fPIC -shared -fsanitize=address,undefined -fno-omit-frame-pointer <copy>/caller.cpp -o <copy>/caller.so
g++ -print-file-name=libasan.so
```

The script passed the returned library path as `LD_PRELOAD`, set `ASAN_OPTIONS=detect_leaks=0:abort_on_error=1` and `UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1`, and ran the copied entry point at two workers on the mini, synthetic cases, extended-CIGAR BAM, and ONT simulation. Leak checking was disabled for the embedding Python runtime; memory access and undefined-behavior checks remained enabled.

Final source-only packaging check (the automatic build produced byte-identical output at one worker):

```sh
rm -- variantcaller/caller.so
variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa automatic_build.vcf 1
cmp automatic_build.vcf final_dev.vcf
rm -- variantcaller/caller.so
ls -lh variantcaller
```
