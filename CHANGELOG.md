## 4.0.0
* new Rust-backed core for bamCoverage, bamCompare, computeMatrix, alignmentSieve and multiBamSummary (rayon multithreading, bigtools-based bigWig I/O), replacing the pure-Python implementations for these five tools; the previous Python implementations remain available as bamCoverage_old, bamCompare_old, computeMatrix_old, alignmentSieve_old and multiBamSummary_old during the transition, but will be removed in a future release
* gzipped GTF/BED region files are now supported in multiBamSummary, computeMatrix and alignmentSieve; gzipped blacklist files are supported in all five Rust-backed tools (multiBamSummary, computeMatrix, alignmentSieve, bamCompare, bamCoverage)
* --exactScaling is removed as this is the only scaling option available with the new backend
* --ignoreDuplicates has been removed from the bamCoverage and bamCompare tools. Duplicate reads can be removed via the --samFlagExclude option (assuming the provided BAM file has duplicate reads marked)
* plotPCA re-implemented with a lightweight scipy/numpy SVD backend. Proper handling of --transpose, --log2/--rowCenter and --ntop options.
* plotly backend removed entirely; plotCorrelation, plotPCA, plotHeatmap, plotProfile and plotEnrichment now use matplotlib, with a new optional --ggplot theme, and computeGCBias's --plotFileFormat plotly option has also been removed
* removed the standalone cm.py colormap module; colormap handling now lives in the plotting tools directly
* plot labels now show sample names only per default (dropped .filtered.bam/.bed suffixes)
* prebuilt wheels now cover Linux manylinux_2_28 and musllinux_1_2 (x86_64 + aarch64) and macOS (Intel + Apple Silicon), built via maturin
* CI overhauled: pytest/rust/planemo test workflows split up (test_pytest.yml, test_rust.yml, test_planemo.yml), zizmor hardening for GitHub Actions, dependabot enabled
* extensive new pytest/cargo test coverage across the Rust-backed tools and plotCorrelation/plotPCA/plotFingerprint data outputs
* --nanAfterEnd doesn't rescale the inner region anymore in reference-point mode
* BED output doesn't show wrong blockstart values anymore
* blacklist filtering is done at bp level instead of genome chunk level for rewritten tools
* alignmentSieve output order matches input order exactly
* --missingDataAsZero no longer takes bases exceeding chromosome bounds as 0 values but rather purges the bins
* large scale values precision slightly altered with new backend (f32 vs f64)

## [4.2.0](https://github.com/deeptools/deepTools/compare/4.1.0...4.2.0) (2027-01-01)


### Features

* add --colors option and document sample order ([#1530](https://github.com/deeptools/deepTools/issues/1530)) ([67e9ed3](https://github.com/deeptools/deepTools/commit/67e9ed3f1bdfa1000a8e8e946bb63bd87f07ae88))
* output is now 6-decimal instead of 2-decimal. ([d38e2ff](https://github.com/deeptools/deepTools/commit/d38e2ff92a1debcea799010d499210693d147649))


### Bug Fixes

* align the Poisson reference with coverage in plotFingerprint's synthetic JSD ([#1550](https://github.com/deeptools/deepTools/issues/1550)) ([38280db](https://github.com/deeptools/deepTools/commit/38280db601409fde67b6073dbb9c23a2e3b86e5d))
* apply --Offset to every read in plotEnrichment ([#1547](https://github.com/deeptools/deepTools/issues/1547)) ([c93f845](https://github.com/deeptools/deepTools/commit/c93f845da4b32f44aed092dcdf0f8833d6a863ee))
* apply zero thresholds in computeMatrix ([#1503](https://github.com/deeptools/deepTools/issues/1503)) ([14f8aa0](https://github.com/deeptools/deepTools/commit/14f8aa0698d44d52b9463a1014a27216d918d282))
* average only covered bases in bigwigCompare and bigwigAverage with --skipNonCoveredRegions ([#1544](https://github.com/deeptools/deepTools/issues/1544)) ([037cc77](https://github.com/deeptools/deepTools/commit/037cc77ea438024fc9da8b6b23db70202befa9fd)), refs [#1267](https://github.com/deeptools/deepTools/issues/1267)
* blacklist is treated half-open again. ([d6f52af](https://github.com/deeptools/deepTools/commit/d6f52af08d0a370c0906045f3c0fce9c4e0e8681))
* centerreads without extendreads no longer drops all of them ([d03f0aa](https://github.com/deeptools/deepTools/commit/d03f0aadffcc6b833072e8f010b9ae6a6b634783))
* compute BPM from the sum of binned counts instead of mapped reads ([#1518](https://github.com/deeptools/deepTools/issues/1518)) ([d38e2ff](https://github.com/deeptools/deepTools/commit/d38e2ff92a1debcea799010d499210693d147649))
* compute MAD from median deviations in Correlation.get_outlier_indices ([#1522](https://github.com/deeptools/deepTools/issues/1522)) ([ef288d6](https://github.com/deeptools/deepTools/commit/ef288d6822a9dd6466dc718fd8d9934202d85130))
* computeMatrixOperations sort no longer mixes rows when a group is omitted ([#1538](https://github.com/deeptools/deepTools/issues/1538)) ([b2e8c7d](https://github.com/deeptools/deepTools/commit/b2e8c7d922b1670c635fa4d1875b78fb4abf08e7))
* computeMatrixOperations subset keeps the right boundaries for samples of different width ([#1549](https://github.com/deeptools/deepTools/issues/1549)) ([c50b105](https://github.com/deeptools/deepTools/commit/c50b1059fc7355d5750f8f12bc13e5c1a21f54d9))
* count reads that overlap the edges of --region ([#1548](https://github.com/deeptools/deepTools/issues/1548)) ([38e8cf7](https://github.com/deeptools/deepTools/commit/38e8cf72073891fea10966caa79447160b02d8e4))
* count spliced reads only once in metagene mode ([d03f0aa](https://github.com/deeptools/deepTools/commit/d03f0aadffcc6b833072e8f010b9ae6a6b634783))
* deduplicate computeMatrix groups ([37ca8c7](https://github.com/deeptools/deepTools/commit/37ca8c7cbd7dbcfc606260ae4275f87ad40edfed))
* don't drop all reads when only --minFragmentLength is set ([#1529](https://github.com/deeptools/deepTools/issues/1529)) ([eeb6c1d](https://github.com/deeptools/deepTools/commit/eeb6c1d2f35562aee72fab2f56c44724a43781b9))
* **filehandler:** report bw write and bed parse errors ([#1517](https://github.com/deeptools/deepTools/issues/1517)) ([a661c9c](https://github.com/deeptools/deepTools/commit/a661c9ca07bb0889f1e26b7659ebdae8db62c44d))
* follow the 4x fragment length limit of --extendReads ([#1543](https://github.com/deeptools/deepTools/issues/1543)) ([b83f170](https://github.com/deeptools/deepTools/commit/b83f1706e5bc0d9d66a03a417b027e9b5f0c2c75))
* handle overlapping blacklist regions in BlacklistIndex ([#1534](https://github.com/deeptools/deepTools/issues/1534)) ([d6f52af](https://github.com/deeptools/deepTools/commit/d6f52af08d0a370c0906045f3c0fce9c4e0e8681))
* keep computeMatrix groups distinct when filenames match ([#1502](https://github.com/deeptools/deepTools/issues/1502)) ([37ca8c7](https://github.com/deeptools/deepTools/commit/37ca8c7cbd7dbcfc606260ae4275f87ad40edfed))
* keep max/2 at one worker on a single CPU ([#1536](https://github.com/deeptools/deepTools/issues/1536)) ([7c80e2e](https://github.com/deeptools/deepTools/commit/7c80e2ec07861bb3a01f6f817391a5a80fd45cb5))
* keep rows that sum to zero with plotCorrelation --skipZeros ([#1540](https://github.com/deeptools/deepTools/issues/1540)) ([3de9bf1](https://github.com/deeptools/deepTools/commit/3de9bf15bef086bf78486358b60dfc94e335e2a7))
* merge overlapping exons when grouping by gene_id ([#1539](https://github.com/deeptools/deepTools/issues/1539)) ([d03f0aa](https://github.com/deeptools/deepTools/commit/d03f0aadffcc6b833072e8f010b9ae6a6b634783))
* nobinnedcounts error type ([d38e2ff](https://github.com/deeptools/deepTools/commit/d38e2ff92a1debcea799010d499210693d147649))
* preserve missing signal when clustering heatmaps ([#1505](https://github.com/deeptools/deepTools/issues/1505)) ([845098f](https://github.com/deeptools/deepTools/commit/845098f50288794dc95b67a354a4336b5acafc6b))
* preserve opposing bigWig scores with skipZeroOverZero ([#1528](https://github.com/deeptools/deepTools/issues/1528)) ([a126abe](https://github.com/deeptools/deepTools/commit/a126abe0d66d725d1557ad4b2d6d7ae47175997c))
* quote multi-value arguments and fix optional outputs in wrappers ([#1509](https://github.com/deeptools/deepTools/issues/1509)) ([3fa1cd9](https://github.com/deeptools/deepTools/commit/3fa1cd9d31ead91b3d38b67d150f3513180e6cb8))
* score singleton and two-row heatmap clusters correctly ([#1504](https://github.com/deeptools/deepTools/issues/1504)) ([2fef1bc](https://github.com/deeptools/deepTools/commit/2fef1bcebeb82ce98d2a8a3c644c74274b5f887d))
* skip reads that skip an exon ([d03f0aa](https://github.com/deeptools/deepTools/commit/d03f0aadffcc6b833072e8f010b9ae6a6b634783))
* write final zero-valued bigwigCompare intervals ([#1506](https://github.com/deeptools/deepTools/issues/1506)) ([a358071](https://github.com/deeptools/deepTools/commit/a35807158d96f155cb4ed2b2c43a580eb68226d7))
* write hanging interval before skipping zero-over-zero bins ([a358071](https://github.com/deeptools/deepTools/commit/a35807158d96f155cb4ed2b2c43a580eb68226d7))


### Performance Improvements

* vectorize pairwise spearman correlation calculation ([#1523](https://github.com/deeptools/deepTools/issues/1523)) ([92223f5](https://github.com/deeptools/deepTools/commit/92223f545ca7dd00ff06dc10f079ea1b885b26f9))


### Documentation

* correct bigwigCompare reciprocal-ratio help ([#1525](https://github.com/deeptools/deepTools/issues/1525)) ([a36f100](https://github.com/deeptools/deepTools/commit/a36f100d3266f26bd7916d5391f0a73d7d069af5))
* fix chrsToSkip parameter name in CountReadsPerBin docstring ([#1520](https://github.com/deeptools/deepTools/issues/1520)) ([66c4cd0](https://github.com/deeptools/deepTools/commit/66c4cd0bb37c8be1b865152e005b8f6bc788b13b))
* fix typo in example_usage.rst ([#1533](https://github.com/deeptools/deepTools/issues/1533)) ([b64cd5f](https://github.com/deeptools/deepTools/commit/b64cd5fcc33650fd0a6f72cd442bcd73ad574ced))
* include AI contribution guides ([#1545](https://github.com/deeptools/deepTools/issues/1545)) ([a5a9774](https://github.com/deeptools/deepTools/commit/a5a977478514a9c9f55f380b0565cbccb63f6534))

## [4.1.0](https://github.com/deeptools/deepTools/compare/4.0.0...4.1.0) (2026-11-17)


### Features

* --colors option for profile line colors in plotHeatmap ([#1427](https://github.com/deeptools/deepTools/issues/1427)) ([afb592f](https://github.com/deeptools/deepTools/commit/afb592f22bc06679df3638b659b1a927493df2e5))
* -p options for plotHeatmap and plotProfile ([ca28de4](https://github.com/deeptools/deepTools/commit/ca28de4d65fc8525f205f551ece340cdea030d44))
* **alignmentSieve:** opt-in --keepTags for shifted BAM output ([#1494](https://github.com/deeptools/deepTools/issues/1494)) ([122334a](https://github.com/deeptools/deepTools/commit/122334abcb125982b352a6548fc59d7673866245))
* deprecate *_old entrypoints ([#1473](https://github.com/deeptools/deepTools/issues/1473)) ([dfbf3e6](https://github.com/deeptools/deepTools/commit/dfbf3e6483ce0440003e51751b6fd37ce13339c5))
* deprecate compute/correctGCbias ([#1471](https://github.com/deeptools/deepTools/issues/1471)) ([ec4fbc8](https://github.com/deeptools/deepTools/commit/ec4fbc8018434f2cf04353d3b58116f09175de00))
* exit if provided number of labels doesn't match number of samples (closes [#1026](https://github.com/deeptools/deepTools/issues/1026)) ([b0a2841](https://github.com/deeptools/deepTools/commit/b0a28418afe6a6b76bff17cf580a41bc607090c5))
* explicit check for local file existence in arg parsing ([#1481](https://github.com/deeptools/deepTools/issues/1481)) ([d9d0656](https://github.com/deeptools/deepTools/commit/d9d0656b2f6bf06ab8ed7dfe695051006c800f91))
* explicit check for start &lt; end in bed ([b0a2841](https://github.com/deeptools/deepTools/commit/b0a28418afe6a6b76bff17cf580a41bc607090c5))
* fingerprint --extendReads uses fragsize from respective bamfile (order independence) ([#1483](https://github.com/deeptools/deepTools/issues/1483)) ([2ec422f](https://github.com/deeptools/deepTools/commit/2ec422fd0db9c8a0322562958461f0787545ff4a))
* PCA drop --transpose/--centerRows as scores are default now in plotPCA ([#1472](https://github.com/deeptools/deepTools/issues/1472)) ([0604617](https://github.com/deeptools/deepTools/commit/060461736e573252f2d00099481086a0279ce7e1))
* script for ESS calculation ([#1474](https://github.com/deeptools/deepTools/issues/1474)) ([cde2aa7](https://github.com/deeptools/deepTools/commit/cde2aa7938cb4af6fe28de1504f94f6928344342))


### Bug Fixes

* --silhouette with --hclust in plotHeatmap ([#1394](https://github.com/deeptools/deepTools/issues/1394)) ([092ffc3](https://github.com/deeptools/deepTools/commit/092ffc3cfc895b8b8081a9557065d7306512fc65))
* bamCompare operation first/second/add/mean/reciprocal_ratio ([eb4d8b6](https://github.com/deeptools/deepTools/commit/eb4d8b62480c5f40ba8c3c8a260520112dce9f4c))
* bamCompare operation first/second/add/mean/reciprocal_ratio orientation ([#1458](https://github.com/deeptools/deepTools/issues/1458)) ([eb4d8b6](https://github.com/deeptools/deepTools/commit/eb4d8b62480c5f40ba8c3c8a260520112dce9f4c))
* bamCoverage --MNase: three centre bases for odd fragment lengths ([#1466](https://github.com/deeptools/deepTools/issues/1466)) ([bf813b1](https://github.com/deeptools/deepTools/commit/bf813b10ac53d9a75b859601a44ae518e1ece04a))
* do not allow RPGC in bamCompare mode anymore (closes [#1404](https://github.com/deeptools/deepTools/issues/1404)) ([b0a2841](https://github.com/deeptools/deepTools/commit/b0a28418afe6a6b76bff17cf580a41bc607090c5))
* remove np.warnings, keep ignores in the function context instead of propagating to end of function/tool ([#1478](https://github.com/deeptools/deepTools/issues/1478)) ([2aab71a](https://github.com/deeptools/deepTools/commit/2aab71a49875ae43b05f6d508432730714e99bb9))


### Performance Improvements

* avoid chromosome-start queries with computeMatrix --nanAfterEnd ([#1489](https://github.com/deeptools/deepTools/issues/1489)) ([221428b](https://github.com/deeptools/deepTools/commit/221428b4f6360a0fb209efde1af3d47367c653ab))
* format and compress computeMatrix output in parallel ([#1491](https://github.com/deeptools/deepTools/issues/1491)) ([b7dd75e](https://github.com/deeptools/deepTools/commit/b7dd75eac4b28a759aefe363f99e79c6cc24240b))
* parse computeMatrix matrices in Rust in read_matrix_file ([#1492](https://github.com/deeptools/deepTools/issues/1492)) ([ca28de4](https://github.com/deeptools/deepTools/commit/ca28de4d65fc8525f205f551ece340cdea030d44))
* reduce computeMatrix memory use when filtering and sorting ([#1484](https://github.com/deeptools/deepTools/issues/1484)) ([13bf814](https://github.com/deeptools/deepTools/commit/13bf814ebd8da4297940d258d669def9d44e548a))


### Documentation

* docs update, preprint citation, drop retired MPI galaxy server, contribution instruction fix ([b38b3b9](https://github.com/deeptools/deepTools/commit/b38b3b9fdd5627f64bf49dac22f2dd67a5536cf6))
* fix visual shift under - strand for alSieve documentation (closes [#1331](https://github.com/deeptools/deepTools/issues/1331)) ([b0a2841](https://github.com/deeptools/deepTools/commit/b0a28418afe6a6b76bff17cf580a41bc607090c5))
* include release DOI in README ([0604617](https://github.com/deeptools/deepTools/commit/060461736e573252f2d00099481086a0279ce7e1))
* make contribution.md a bit more verbose ([0604617](https://github.com/deeptools/deepTools/commit/060461736e573252f2d00099481086a0279ce7e1))
* make sure changelog in docs reflects changelog in repo ([#1469](https://github.com/deeptools/deepTools/issues/1469)) ([51e50dd](https://github.com/deeptools/deepTools/commit/51e50dd0543a84392ebec09ac090f95da56577fc))
* more verbose help on filterRNAstrand (closes [#1248](https://github.com/deeptools/deepTools/issues/1248)) ([b0a2841](https://github.com/deeptools/deepTools/commit/b0a28418afe6a6b76bff17cf580a41bc607090c5))
* normalizeUsing in parserCommon has None explained first (closes [#1311](https://github.com/deeptools/deepTools/issues/1311)) ([b0a2841](https://github.com/deeptools/deepTools/commit/b0a28418afe6a6b76bff17cf580a41bc607090c5))
* step by step in docs points to zenodo files, osx install instructions simplified ([#1482](https://github.com/deeptools/deepTools/issues/1482)) ([1143e6d](https://github.com/deeptools/deepTools/commit/1143e6d102bac018f2b2fa3416c50a24f297981e))
* update ess for latest assemblies in listed table ([cde2aa7](https://github.com/deeptools/deepTools/commit/cde2aa7938cb4af6fe28de1504f94f6928344342))

## 3.5.6
* minimal supported python version raised to 3.9 (numpy >= 2 support); NaN handling switched to np.nan
* drop conda usage in pypi/test/planemo CI in favor of pip installs; samtools now pulled from conda-forge/bioconda where still needed in CI
* include GRCm39 in the effective genome size docs
* add ARM/osx specific installation instructions
* computeMatrix: ensure --beforeRegionStartLength/-b and --afterRegionStartLength/-a are always treated as positive values
* minor --version output fixes in plotCoverage and multiBigwigSummary

## 3.5.5
* drop support for python 3.7
* doc fixes (argparse properly displayed, minor changes in installation instructions)
* deepblue support stops
* initiate deprecation of tight_layout in plotheatmap, in favor of constrained_layout. Minor changes in paddings, etc can occur (but for the better).
* documentation changes to improve ESS tab, table constraints have been lifted & sphinx_rtd_theme to v2.0.0
* upload artifact in gh test runner pinned to 3
* Try to get the number of processors from sched_getaffinity, to avoid using to many in job submissions for example. #1199
* Fix typo in estimateScaleFactor that fixes broken argparsing. #1286

## 3.5.4
* error handling and cases for bwAverage with >2 samples
* Tick.label deprecation for mpl 3.8
* minimal mpl version is 3.5
* cicd update for pypi push

## 3.5.3
* requirement cap for matplotlib lifted (changes in plotting can occur)
* nose has been deprecated in favor of pytests
* pytests run with python 3.7 - 3.11
* toml file for installation, requirements, versioning and executables
* planemo tests updated to galaxy 23.1
* custom github action runner deprecated
* deprecation of np types for builtin types
* stricter label checks and validator in galaxy

## 3.5.2
* new subcommand: Bigwig average #1169
* dendogram of plotCorrelation now matches each cell correctly
* Fix label options
* add pool
* several other bugs fixed: #1159, #1185, #1172, #1181, #1183
* Fix galaxy tests, separate planemo and update pypi push only on tag releases
* upload artifact
* allow 1 or 2 lines diff for bowtie2 program
* change github action to get artifacts
* fix plotPCA
* try to fix old samtools installed
* add forgotten channels
* default chunklength increased for alignmentSieve
* chunklength in alignmentSieve is a CLI argument now
* suppress lack of index warnings from pysam
* fixedStep in bedGraph output to avoid merging bins with equal values

## 3.5.1
* cmp usage is updated to fit the recent mpl updates.
* The requirements.txt is updated.
* "NA" occurences in plotFingerprint.py have been replaced by numpy.NAN (PR #1002)
* computeMatrixOperations.xml is fixed (brought up in #1003)
* plotly error is fixed. (issue #1013)
* relase version is updated in planemo.sh
* fixed galaxy tests
* A bug is taken care of in computeMatrixOperations.py / dataRange
* in plotProfile.py legen location is changed from auto to best (issue #1042)

## 3.5.0

 * Fixed a small issue in computeGCBias (issue #969)
 * Added dataRange to computeMatricOperation to return min,max,median and 10th and 90th percentile.
 * Fixed a small typo in bamCompare. (issue #966)
 * Save the output matrix of the plotheatmap in a format to be compatible with running plotheatmap on it again.(issue #953)
 * Different colors can now be set by user for plotProfile --plotType heatmap (issue #956)
 * Added the `auto` option to the zMin and zMax of plotHeatmap. (issue #908)
 * Added `--sortUsingSamples` and `--clusterUsingSamples` to the plotHeatmap galaxy wrapper. (issue #976)

## 3.4.3

 * Changed iteritems() in estimateEscaleFactor to its python3 compatible items().
 * Added the missing argument (--clusterUsingSamples) to plotProfile.

## 3.4.2

 * Programmed around a bug in matplotlib that prevented the plotCorrelation scatter plot from working. See https://bioinformatics.stackexchange.com/questions/12830/plot-correlation-between-several-bam-files/12831

## 3.4.1

 * Prevented temporary bedGraph files from being written to (possibly small) shared-memory drives even when TMPDIR is set to somewhere else. Now shared memory is only used if requested by setting TMPDIR (or other appropriate environment variables) to `/dev/shm`.
 * Fixed a bug in bamPEFragmentSize that caused incompatibility with newer matplotlib releases. (issue #928)

## 3.4.0

 * Fixed a bug in one of the Galaxy wrappers.
 * Added the `--lineAtTickMarks` option to `plotHeatmap` so that there are dashed vertical lines for each tick mark in the plot. (issue #924)

## 3.3.2

 * Fixed --yAxisLabel in plotProfile (issue #889)
 * Fixed a small X-axis tick offset issue. This caused the location of tick marks in profile plots to be shifted to the left by 0.5 to 1 bin. This was generally not notable, only really appearing when very few bins (e.g., 4) were used. The issue was mostly that the end tick would appear after the end of the plot, since its coordinate was the end of the bin. (issue #888)
 * multiBamSummary and multiBigwigSummary no longer exclude small bins at the end of genomic chunks. multiBamSummary now has a `--genomicChunkSize` option in case users need to control the size of the genome used for multiprocessing for consistency. (issue #887)
 * Added 4 new colormaps, which were copied from the seaborn project (issue #879). These are: rocket, mako, vlag, and icefire.
 * Fixed an issue in the Galaxy wrapper of plotCorrelation where the X and Y.
 * Fixed an issue with the `--Offset` option, where a single negative value wouldn't include only a single position, but rather that base through the end of the read. (stems from issue #902)
 * Clustered output from plotHeatmap and plotProfile now allow computing the silhouette score of each row. This is printed in the returned BED file as the last column.

## 3.3.1

 * Fixed `--plotNumbers` not working in `plotCorrelation`. This was issue #838.
 * Fixed compatibility with matplotlib 3 and restrict to at least that version.
 * The Y-axis labels should once again appear in both plotHeatmap and plotProfile (issue #844). This was related to the previous point.
 * Testing is no longer performed with python 2.7, which will reach end of life in a couple months.
 * Various documentation updates (issues #868, #867 and #851).
 * Increased support for BED files with track header lines (issue #866).

## 3.3.0

 * `plotCoverage` now has a `--BED` option, to restrict plots and output to apply to a specific set of regions given by a BED or GTF file or files (issue #829).
 * `plotCoverage` now has a `--DepthSummary` option, which produces a summary similar to GATK's DepthOfCoverage (issue #828).
 * `plotCoverage` is now able to compute coverage metrics for arbitrary coverage thresholds using multiples of the `-ct` option (e.g., `-ct 0 -ct 10 -ct 20 -ct 30`).

## 3.2.1

 * Changed a bug in `estimateReadFiltering` where the estimated number of filtered reads was typically too low.
 * Made an internal change that should drastically reduce the memory requirements of many tools. This slightly increases run time, but as the resulting resource usage is much more attractive this is judged worthwhile.
 * An informative error message is now produced with `bamCoverage` if RPGC normalization is requested but no effective genome size is provided (issue #815).
 * Fixes some issues with y-axis scaling (issue #822)

## 3.2.0

 * Added access in the Galaxy wrapper to the `--labels` option in most tools (issue #738)
 * Added the `std` plot type to plotProfile in Galaxy (issue #782)
 * `bamCompare` now has a `--skipZeroOverZero` option to allow skipping bins where both input files lack coverage (issue #785)
 * `bamCompare` and `bigwigCompare` can now take two pseudocounts, in case you want a different value for the numerator and the denominator (issue #784)
 * `multiBamSummary` now has a `--scaleFactors` option, which computes scale factors in the same manner as DESeq2 to a file. Note that the produced scaling factors are meant to be used with `bamCoverage`. If you want to use them directly in DESeq2 (or a similar package) you will need to invert them (take 1/scale factor). (issue #800)
 * Fixed an issue with large numbers of samples and small genome sizes sometimes causing nothing to be processed. (issue #801)

## 3.1.3

 * Added the `--legendLocation` option in the Galaxy wrappers for plotProfile and plotHeatmap
 * More thoroughly checked that output files can be written (issue #764).
 * `bamCompare` and `bigwigCompare` can now take two pseudocounts, in case you want a different value for the numerator and the denominator (issue #784)

## 3.1.2

 * Added a `--markers` option to `plotPCA`, courtesy of @sklasfeld.
 * `computeMatrixOperations rbind` now properly supports multiple region groups (issue #742)
 * Fixed the usage of `--xRange` and `--yRange` with `plotCorrelation` (issue #709)

## 3.1.1

 * Fixed the `--outFileNameData` option in `plotProfile` when `computeMatrix reference-point --referencePoint center` was used. This caused an error previously. (issue #727)
 * RPGC normalization and the `--scaleFactor` option in `bamCoverage` are no longer mutually exclusive.
 * Increased the default plot width in plotPCA (issue #738)

## 3.1.0

 * The `--centerReads` option in `bamCoverage` is now compatible with `--Offset` (previously `--centerReads` was silently ignored if `--Offset` was specified). (issue #693)
 * `bamCoverage` and `bamCompare` now have an `--exactScaling` option. Instead of using a random sample of alignment to compute the scaling factor, this causes all reads in the file to be used. This is significantly slower, but helpful in situations where reads that should be excluded clump together on the genome (i.e., when sampling based on location is likely to be inaccurate).
 * `plotCorrelation --whatToPlot scatterplot` now has `--xRange` and `--yRange` options rather than just `--maxRange`. (issue #709)
 * `computeMatrixOperations` can now be used to change sample and group names.
 * `computeMatrixOperations` can now filter rows by minimum and/or maximum value.
 * `--maxThreshold` and `--minThreshold` are now more consistently honoured. (#702)
 * Fixed region handling when using files on deepBlue (#700)
 * Using `--normalizeUsing RPGC` with `bamCompare` will now result in a fatal error, rather than a simple warning and the settings being changed under the hood. (#718)
 * Related to the last point, setting `--normalizeUsing` to anything other than `None` will result in an error unless `--scaleFactorsMethod None` is also used. This is to prevent people from accidentally getting unintended normalization.
 * bamPEFragmentSize no longer exploids its memory use with multiple large BAM/CRAM files (#720). Many other tools will also benefit from this change.

## 3.0.2

 * Fixed an issue regarding under sampling alignments in some cases with computing scaling factors. This was issue #690. The resolution isn't perfect, it's hard to know how many reads really need to be sampled for things like RNA-seq.
 * `computeMatrix` now has a `--verbose` option. Setting this will drastically increase the verbosity of the messages sent to the screen. Only do this for debugging. `--quiet` will disable this completely (as well as all other messages printed to screen).
 * Fixed handling of `--sortUsing region_length` in `plotHeatmap`. This now works properly for `--referencePoint center` and `--referencePoint TES`, where in the latter case the dashed line is drawn at the region start. The documentation has been updated to mention this. (issue #671)
 * The reference point label specified by `computeMatrix reference-point` is now respected by plotHeatmap and plotProfile. So if you used `computeMatrix reference-point --referencePointLabel center` then 'center' will now appear as the tick label in your heatmaps and profiles automatically. (issues #606 and #683)
 * Enabled using regions with a `.` in the chromosome name in the Galaxy wrappers (issue #692)

## 3.0.1

 * Fixed the `--perGroup` option in plotProfile and plotHeatmap when multiple groups were being used. In version 3.0.0, this would typically cause an error and deepTools to crash. (issue #673)
 * Fixed a few issues with the Galaxy wrappers. Thanks to Ralf Gilsbach, Claudia Keller, and @bgruening (e.g., issue #678)

## 3.0.0

 * plotCorrelation` now has `--log1p` and `--maxRange` options if a scatter plot is produced. `--log1p` plots the natural log of the values (plus 1). `--maxRange` sets the maximum X and Y axis ranges. If they would normally be below this value then they are left unchanged. (issue #536)
 * The PCA plot now includes "% of var. explained" in the top axis labels. (issue #547)
 * `plotProfile` and `plotHeatmap` now have a `--labelRotation` option that can rotate the X-axis labels. This is one of the more common requests for customization. For further customization, please modify your .matplotlibrc file or save as a PDF and modify further in Illustrator or a similar program. (issue #537)
 * The `--ignoreDuplicates` algorithm has been updated to better handle paired-end reads. (issue #524)
 * Added the `estimateReadFiltering` tool to estimate how many reads would be filtered from a BAM file or files if a variety of desired filtering criterion are applied (issue #518).
 * Rewrote the bigWig creation functions so there are no longer steps involving creating a single large bedGraph and then sorting it. That was a hold-over from previous versions that used UCSC tools. This was issue #546. This also means that there are no longer any required external programs (previously, only `sort` was required).
 * `plotPCA` can now be run on the transposed matrix, as is typically done with RNAseq data (e.g., with deepTools). Further, matplotlib is now no longer used for computing the PCA, but rather an SVD is performed and the results directly used. The options `--transpose` and `--ntop` were also added. The former computes the PCA of the transposed matrix and the latter specifies how many of the most variable rows in the matrix to use. By default, the 1000 most variable features are used. In the (now optional) plot, the `--PCs` option can now be used to specify which principal components to plot. Finally, the unbiased standard deviation is used in the out, as is done by `prcomp()` in R.  This was issue #496.
 * Symbol colors for `plotPCA` can now be specified. (issue #560)
 * `plotFingerprint` always returns the synthetic JSD, even if no `--JSDsample` is specified. (issue #564)
 * `plotEnrichment` will only read in annotation files a single time rather than in each thread. This prevents terrible performance when using many tens of millions of BED/GTF regions at the expense of a slight memory increase. (issue #530)
 * Fixed a small bug generally affecting `plotFingerprint` where BAM files without an index were processed as bigWig files, resulting in a confusing error message (issue #574). Thanks to Sitanshu Gakkhar for poiting this out!
 * `bamPEFragmentSize` now has `--table` and `--outRawFragmentLengths` options. The former option will output the read/fragment metrics to a file in tabular format (in addition to the previous information written to the screen). The latter option will write the raw read/fragment counts to a tsv file. The format of the file is a line with "#bamPEFragmentSize", followed by a header line of "Size\tOccurences\tSample", which should facilitate processing in things like R. (issue #572)
 * `bamPEFragmentSize` will now plot the read length distribution for single-end BAM files. Note that if you mix single and paired-end files that the resulting plots may be difficult to interpret.
 * The various plot commands do not actually have to plot anything, instead they can optionally only print their raw metrics or other text output. This is mostly useful with large numbers of input files, since the resulting plots can become quickly crowded. (issue #5719
 * Expanded the metrics output by `bamPEFragmentSize` such that it now fully replaces Picard CollectInsertSizeMetrics (issue #577).
 * "plotly" is now available as an output image format for all tools. Note that this is not really an image format, but rather an interactive webpage that you can open in your browser. The resulting webpages can be VERY large (especially for `plotHeatmap`), so please keep that in mind. Further, plotly does not currently have the capabilities to support all of deepTools' features, so note that some options will be ignored. For privacy reasons, all plotly files are saved locally and not uploaded to the public plot.ly site. You can click on the "Export to plot.ly" link on the bottom right of plotly output if you would like to modify the resulting files.
 * `bamCoverage` no longer prints `normalization: depth` be default, but rather a more accurate message indicating that the scaling is performed according to the percentage of alignments kept after filtering. This was originally added in #366 (issue #590).
 * The output of `plotFingerprint --outRawCounts` now has a header line to facilitate identification by MultiQC.
 * `plotPCA` now has a `--log2` option, which log2 transforms the data before computing the PCA. Note that 0.01 is added to all values to 0 doesn't become -infinity.
 * `computeGCBias` no longer requires a fragment length for paired-end datasets. This was apparently always meant to be the case anyway. (issue #595)
 * `computeMatrixOperations sort` can now properly perform filtering of individual regions, as was originally intended (issue #594)
 * `plotCoverage --outRawCounts` now has another line it its header, which is meant to aid MultiQC.
 * There is no longer a configuration file. The default number of threads for all tools is 1. See issue #613.
 * `bamCoverage` and `bamCompare` have rewritten normalization functions. They have both added CPM and BPM normalization and, importantly, filtering is now done **before** computing scaling factors. A few of the options associated with this (e.g., `--normalizeUsingRPKM`) have been replaced with the `--normalizeUsing` option. This behavior represents a break from that seen in earlier versions but should be easier to follow and more in line with what users expect is happening. The syntax for normalization has been reworked multiple times (see #629).
 * Fixed issue #631
 * `computeMatrix` now repeats labels for each column in a plot. This is convenient if you later want to merge reference-point and scale-regions runs and still have correct tick marks and labels in plotHeatmap/plotProfile (issue #614). Note that the output of computeMatrix and computeMatrixOperations can not be used with older versions of deepTools (but output from previous versions can still be used).
 * `plotHeatmap --sortRegions` now has a `keep` option. This is identical to `--sortRegions no`, but may be clearer (issue #621)
 * `plotPCA --outFileNameData` and `plotCorrelation --outFileCorMatrix` now produce files with a single comment line (i.e., '#plotPCA --outFileNameData' and '#plotCorrelation --outFileCorMatrix'). These can then be more easily parsed by programs like MultiQC.
 * All functions that accept file labels (e.g., via a `--samplesLabel` option) now also have a `--smartLabels` option. This will result in labels comprised of the file name, after stripping any path and the file extension. (issue #627)
 * The `-o` option can now be universally used to indicate the file to save a tool's primary output. Previously, some tools use `-o`, some used `-out` and still others used things like `-hist` or `-freq`. This caused annoyance due to having to always remember the appropriate switch. Hopefully standardizing to `-o` will alleviate this. (issue #640)
 * Using a --blackListFileName with overlapping regions will typically now cause the various deepTools programs to stop. This is to ensure that resulting scale factors are correct (issue #649)
 * `bamCoverage` is a bit more efficient with small BAM files now due to underlying algorithmic changes. Relatedely, bamCoverage will skip some unnecessary estimation steps if you are not filtering reads, further speeding processing a bit. (issue #662)
 * Added support for CRAM files. This requires pysam > 0.13.0 (issue #619).

## 2.5.7

 * Fixed a small bug that caused computation to stop. This was related to a change made for release 2.5.5.

## 2.5.6

 * Fixed a bug where deepTools in python3 can't handle npz file labels created under python 2.

## 2.5.5

 * Updated blacklist handling such that an error is thrown on overlapping regions.

## 2.5.4

 * Fixed issue #612, which only occurs when unaligned reads have a position assigned to them.
 * Ticks in the profile plot at the top of the output of `plotHeatmap` should now always line up properly. (issue #616)

## 2.5.3

 * Fixed a bug in `plotEnrichment`, the `--keepExons` option with a BED12 file would cause an error. (issue #559)
 * `bamCoverage` now doesn't cause and error to be thrown by `sort` in there are "/spaces in quoted path/". (issue #558)

## 2.5.2

 * Fixed a bug in `bamCoverage` that can cause crashes when python3 is used.
 * Fixed a bug in the multiBigwigSummary Galaxy wrapper.
 * A more reasonable exit code (not 0) is now returned if there's a mismatch in the label and file number.
 * `plotFingerprint` no longer tries to use illegal line designators (issue #538)
 * Various documentation fixes

## 2.5.1

 * Added universal new line support to deeptoolsintervals (issue #506).
 * Fixed a few issues with correctGCBias under python 3.5 (thanks to @drakeeee)
 * Setting `--minThreshold 0.0` or `--maxThreshold 0.0` now works properly. Previously, setting either of these to 0 was ignored. (issue #516)
 * You can now specify the plot width and height in `plotPCA` and `plotCorrelation` (heatmap only) with the `--plotWidth` and `--plotHeight` parameters. (issue #507)
 * plotCoverage no longer clips the top off of plots. Further, you can now set the plot width and height with `--plotWidth` and `--plotHeight`. (issue #508)
 * In bamCoverage, specifying `--filterRNAstrand` no longer results in `--extendReads` being ignored. (issue #520)
 * `plotFingerprint` and `plotEnrichment` no longer require producing a plot, which is useful if you only need QC metrics and are using a LOT of samples (such that matplotlib would crash anyway). This hasn't been implemented in Galaxy, but can if people would like it. (issues #519 and #526)
 * `computeMatrix` now accepts a `--samplesLabel` option, which is useful in those cases when you aren't immediately running `plotHeatmap` and don't have terribly descriptive file names (issue #523)
 * If you use `plotFingerprint` with the `--JSDsample` option and forget to list that file under `--bamfiles` it will be added automatically and the file name added to the labels if needed (issue #527)
 * Various Galaxy wrapper fixes

## 2.5.0

 * Fix a bug where using regions with the same name in multiple BED files in computeMatrix caused downstream problems in plotHeatmap/plotProfile (issue #477).
 * If computeMatrix/plotHeatmap/plotProfile is asked to sort the output matrix, it now does so by ignoring NaN values. Previously, any row with an NaN was placed at the top of the output (issue #447).
 * Fixed issue #471
 * Various Galaxy wrapper fixes
 * There is now a `--rowCenter` option in `plotPCA`, which can be used to make each row of the matrix used in the PCA to have a mean of 0. This can be useful in cases where there's extreme region-based depth variation that is shared between all samples. This was issue #477.
 * The --Offset option is now available in `plotEnrichment`. This was issue #481.
 * The maximum coverage allowed while calculating the Jensen-Shannon distance in `plotFingerprint` has been increased to 2 million and an informational message containing the number of bins above this value is printed to the standard output.
 * `bamCoverage` now respects the `--scaleFactor` argument even if not other normalization is performed (issue #482).
 * The `--minFragmentLength` and `--maxFragmentLength` options now respect single-end reads. For SE reads, these parameters refer to the number of aligned bases (i.e., splicing is ignored). This was issue #489.
 * `--yMin` and `--yMax` can now be lists of values in `plotHeatmap`. This was issue #487. Note that the plots are not perfectly aligned if you do this.

## 2.4.3

 * Fixed incorrect label ordering in the `plotCorrelation` command with the `--outFileCorMatrix` options.
 * Fixed bug #491, which involved python 3 and bamCoverage.

## 2.4.2

 * Fixed an issue where `computeMatrix reference-point --referencePoint center` would break if 1-base regions were used. This was bug #456.
 * `plotCorrelation` with `--outFileCorMatrix` now works with `--labels` again (thanks to @sklasfeld for supplying the patch).
 * `bigwigCompare` and `bamCompare` can now return the average (mean) of two input files (issue #467).

## 2.4.1

 * Setting --zMin to the same value as --zMax, whether intentionally or because the --zMax value computed by deepTools happens to be now larger than the desired value, will result in the maximum value in the dataset being used (internally, --zMax gets set to None).
 * Scale factor is now set to 1 in bamCoverage if no normalization is used. The fact that this wasn't being done previously was a bug.
 * Fixed a bug (#451) affecting BED files with a `deepTools_group` column that caused a problem with `--sortRegions keep` in computeMatrix.
 * Fixed a bug where some matrices produced with `computeMatrixOperations cbind` would result in the right-most samples sometimes getting squished due to having ticks outside of their graph bounds. Ticks are now scaled if they don't match the data range (issue #452).
 * In plotFingerprint, the number of reads per-bin are no longer used. Instead, the sum of the per-base coverage (or signal if bigWig input is used) is used. This leads to more similar metrics produced by us and others regarding things like Jensen-Shannon metrics. For those just interested in the plots, there's little effective change here.

## 2.4.0

 * The --Offset option to bamCoverage can now take two values, which can be used to specify a range within each alignment of bases to use. As an example, `--Offset 5 -1` will use ignore the first 4 bases of an alignment (accounting for orientation) and use only the 5th through last base. This can be useful for things like ATACseq (see #370).
 * Read extension can now be used in conjunction with --Offset in bamCoverage.
 * plotFingerprint can now output quality metrics, including the Jensen-Shannon distance if a reference sample is specified (see #328). Additionally, various statistics from CHANCE can be produced.
 * Switched from using the 'twobitreader' python module to our new custom 'py2bit' module for accessing 2bit files. This fixes the performance regression seen in computeGCBias starting in version 2.3.0 (#383).
 * `bigwigCompare`, `computeMatrix`, and `multiBigwigSummary` can read signal files hosted on [deepBlue](http://deepblue.mpi-inf.mpg.de/).
 * Fixed a minor bug in `deeptools`, where the `--version` option was ignored (see #404).
 * Text in SVG and PDF files is now actual text and not a path (see #403).
 * The `--maxFragmentLength` option in bamCoverage now alters the `maxPairedFragmentLength` that is otherwise hard-coded (see #410).
 * Added the `computeMatrixOperations` tools, which can be used to sort/reorder/subset/filter/combine the output of `computeMatrix`.
 * `computeMatrix --sortRegions` has a new `keep` option, which is the default. This mimics the behavior in deepTools prior to 2.3.0 where the output order matched the input order. This is, of course, a bit slower, so if the order doesn't matter then use `no`.
 * Fixed issue #435, where `plotHeatmap --sortRegions region_length` would crash with an error.
 * Output bedGraph files are now sorted (#439).
 * Values stored in bedGraph files (and therefore placed into bigWig files) now use python's "general" format with 6 digits of precision. This tends to produce slightly larger files, but with less loss for values near 0 (see #438).
 * Corrected how computeGCBias determines the lambda parameter, which should only really affect very atypical experiments (i.e., correctGCBias would have crashed is this greatly affected you).

## 2.3.6

 * multiBamSummary will now not automatically append .npz to the output file name if it's not present. This was bug #436
 * Fixed a bug with plotHeatmap where --yMin and --yMax didn't work

## 2.3.5

 * Various Galaxy wrapper fixes (e.g., issue #415 and #417)
 * Fixed issue #413, wherein the --nanAfterEnd option sometimes causes computeMatrix to throw an error.
 * Fixed issue #416, wherein --outRawCounts in multiBamSummary and multiBigwigSummary would cause an error if python3 was being used.

## 2.3.4

 * Fixed bug #405, which dealt with the SES normalization in bamCompare (it was producing an error and terminating the program).
 * Fixed bug #407, which dealt with multiBamSummary or multiBigwigSummary bins and saving the raw data. This was causing an error and the program to terminate.

## 2.3.3

 * Fixed a bug wherein proper pairs where being incorrectly called improper pairs, thereby causing slightly incorrect read extension.

## 2.3.2

 * The deeptoolsinterval module was modified to speed up plotEnrichment, which was taking forever to finish.

## 2.3.1

 * This release has no real code changes, the 2.3.0 release on pypi was missing files.

## 2.3.0

 * Modified how normalization is done when filtering is used. Previously, the filtering wasn't taken into account when computing the total number of alignments. That is now being done. Note that this uses sampling and will try to sample at least 100000 alignments and see what fraction of them are filtered. The total number of aligned reads is then scaled accordingly (#309).
 * Modified how normalization is done when a blacklist is used. Previously, the number of alignments overlapping a blacklisted region was subtracted from the total number of alignments in the file. This decreased things a bit too much, since only alignments falling completely within a blacklisted region are actually excluded completely (#312).
 * BED12 and GTF files can now be used as input (issue #71). Additionally, multiBamSummary, multiBigwigSummary and computeMatrix now have a --metagene option, which allows summarization over concatenated exons, rather than include introns as well (this has always been the default). This was issue #76.
 * Read extension is handled more accurately, such that if a read originates outside of a bin or BED/GTF region that it will typically be included if the --extendReads option is used and the extension would put it in a given bin/region.
 * deepTools now uses a custom interval-tree implementation that allows including metadata, such as gene/transcript IDs, along with intervals. For those interested, the code for this available separately (https://github.com/dpryan79/deeptools_intervals) with the original C-only implementation here: https://github.com/dpryan79/libGTF.
 * The API for the countReadsPerBin, getScorePerBigWigBin, and mapReduce modules has changed slightly (this was needed to support the --metagene option). Anyone using these in their own programs is encouraged to look at the modified API before upgrading.
 * Added the `plotEnrichment` function (this was issue #329).
 * There is now a `subsetMatrix` script available that can be used to subset the output of computeMatrix. This is useful for preparing plots that only contain a subset of samples/region groups. Note that this isn't installed by default.
 * The Galaxy wrappers were updated to include the ability to exclude blacklisted regions.
 * Most functions (both at the command line and within Galaxy) that process BAM files can now filter by fragment length (--minFragmentLength and --maxFragmentLength). By default there's no filtering performed. The primary purpose of this is to facilitate ATACseq analysis, where fragment length determines whether one is processing mono-/di-/poly-nucleosome fragments. This was issue #336.
 * bamPEFragmentSize now has --logScale and --maxFragmentLength options, which allow you to plot frequencies on the log scale and set the max plotted fragment length, respectively. This was issue #337.
 * --blackListFileName now accepts multiple files.
 * bamPEFragmentSize now supports multiple input files.
 * If the sequence has been removed from BAM files, SE reads no longer cause an error in bamCoverage if --normalizeTo1x is specified. In general, the code that looks at read length now checks the CIGAR string if there's no sequence available in a BAM file (for both PE and SE datasets). This was issue #369.
 * bamCoverage now respects the --filterRNAstrand option when computing scaling factors. This was issue #353.
 * computeMatrix and plotHeatmap can now sort using only a subset of samples
 * There is now an --Offset option to bamCoverage, which allows having the signal at a single base. This is useful for things like RiboSeq or GROseq, where the goal is to get focal peaks at single bases/codons/etc.
 * The --MNase option to `bamCoverage` now respects --minFragmentLength and --maxFragmentLength, with defaults set to 130 and 200.

## 2.2.4

 * Fix the incorrectly oriented dendrogram in plotCorrelation (issue #350). Relatedly, we're bumping the minimum version of scipy required to one where this is correct.

## 2.2.3

 * Fixed issue #334, where computeGCBias wasn't properly handling the black list option.

## 2.2.2

 * Fixed labels when hierarchical clustering is used (they were off by one previously).
 * Fixed a bug wherein bamCompare couldn't work with a blacklist
 * Fixed yet another change in pysam, though at least in this case is was fixing a previous problem

## 2.2.1

 * Fixed a bug introduced in version 2.2.0 wherein sometimes a pre-2.2.0 produced matrix file could no longer be used with plotHeatmap or plotProfile (this only happened when --outFileNameData was then used).
 * Finally suppressed all of the runtime warnings that numpy likes to randomly throw.
 * Worked around an undocumented change in pysam-0.9.0 that tended to break things.

## 2.2.0

 * plotFingerprint now iterates through line styles as well as colors. This allows up to 35 samples per plot without repeating (not that that many would ever be recommended). This was issue #80.
 * Fixed a number of Galaxy wrappers, which were rendered incorrectly due to including a section title of "Background".
 * A number of image file handles were previously not explicitly closed, which caused occasional completion of a plot* program but without the files actually being there. This only happened on some NFS mount points.
 * The Galaxy wrappers now support the `--outFileNameData` option on plotProfile and plotHeatmap.
 * Added support for blacklist regions. These can be supplied as a BED file and the regions will largely be skipped in processing (they'll also be ignored during normalization). This is very useful to skip regions known to attract excess signal. This was issue #101.
 * Modified plotPCA to include the actual eigenvalues rather than rescaled ones. Also, plotPCA can now output the underlying values (issue #231).
 * Regions within each feature body can now be unscaled when using `computeMatrix`. Thus, if you're interested in unscaled signal around the TSS/TES then you can now use the `--unscaled5prime` and `--unscaled3prime` options. This was issue #108.
 * bamCoverage now has a `--filterRNAstrand` option, that will produce coverage for only a single strand. Note that the strand referred to is the DNA strand and not sense/anti-sense.
 * Issues with plotHeatmap x-axis labels were fixed (issue #301).

## 2.1.1

 * Fixed a how the --hclust option was handled in plotHeatmap/plotProfile. This gets around a quirk in scipy.
 * A bug involving processing comment lines in BED files was corrected (issue #288)
 * The Galaxy wrappers are now automatically tested with each modification.
 * plotCoverage and plotFingerprint in Galaxy now accept 1 or more BAM files rather than at least 2 files.

## 2.1.0

 * Updates to many of the Galaxy wrappers and associated documentation.
 * A bug was fixed in how chromosome names were dealt with in bigWig files. If you ever received errors due to illegal intervals then that should now be fixed. This was issue #250
 * plotProfile now has an --outFileNameData option for saving the underlying data in a text format.
 * correctGCBias ensures that the resulting BAM file will pass picard/HTSJDK's validation if the input file did (issue #248)
 * The default bin size was changed to 10, which is typically a bit more useful
 * The --regionsLabel option to plotProfile and plotHeatmap now accepts a space-separated list, in line with --samplesLabel
 * BAM files that have had their sequences stripped no longer cause an error
 * bamPEFragmentSize now has -bs and -n options to allow adjusting the number of alignments sampled. Note that the default value is auto-adjusted if the sampling is too sparse.
 * bamPEFragmentSize now accepts single-end files.
 * The --hclust option to plotProfile and plotHeatmap continues even if one of the groups is too small for plotting (matplotlib will produce a warning that you can ignore). This was issue #280.

## 2.0.1

 * A critical bug that prevented plotPCA from running was fixed.
 * multiBamCoverage was renamed to multiBamSummary, to be in better alignment with multiBigwigSummary.
 * computeGCBias and correctGCBias are now more tolerant of chromosome name mismatches.
 * multiBigwigSummary and multiBamSummary can accept a single bigWig/BAM input file, though one should use the
   --outRawCounts argument.

## 2.0.0

 * Documentation improved and migrated to http://deeptools.readthedocs.org The API to use deepTools modules is now
   part of the documentation and includes a tutorial.
 * Allow multiple bigwig files in computeMatrix that can be clustered together
 * computeMatrix now accepts multiple bed files. Each bed file is considered as a group. Labels are automatically
   added based on the file names.
 * When computing read coverage now splited reads are understood. This is convenient for computing the
   coverage of for RNA-seq data.
 * New quality control tool 'plotCoverage' to plot the coverage over base pairs for multiple samples
 * renaming of --missingDataAsZero to --skipNonCovered regions for clarity in bamCoverage and bamCompare
 * New analysis tool plotPCA that visualizes the results from principal component analysis
 * New option in bamCoverage `--MNase` that will compute the read coverage only considering 2 base pairs at the
   center of the fragment.
 * Make read extension optional. Remove the need to specify a default fragment length for most of the tools. Now, when
   read extension is enabled and the bam files contain paired en data, the mean fragment length is automatically
   calculated by sampling the read pairs in the bam file. The --doNotExtendPairedEnds and --fragmentLentgh parameters
   are no longer used and the new --extendReads parameter was added.
 * Dramatically improved bigwig related tools by using the new pyBigWig module. Eliminated the requirement for the
   UCSC program `bigWigInfo`
 * renamed heatmapper to plotHeatmap and profiler to plotProfile
 * added hierarchical clustering, besides k-means to plotProfile and plotHeatmap
 * improved plotting features for plotProfile when using 'overlapped_lines' and 'heatmap' plot types
 * Resolved an error introduced by numpy version 1.10 in computeMatrix
 * plotting of correlations (from bamCorrelate or bigwigCorrelate) was separated from the computation of the
   underlying data. A new tool, plotCorrelation was added. This tool can plot correlations as heatmaps or as scatter
   plots and includes options to adjust a large array of visual features.
 * Fixed issue with bed intervals in bigwigCorrelate and bamCorrelate and a user specified region.
 * Correlation coefficients can be computed even if the data contains NaNs
 * Allow computeMatrix to read files with DOS newline characters
 * Added option --skipChromosomes to  bigwigCorrelate, for example to skip all 'random' chromosomes. bigwigCorrelate
   now also considers chromosomes as identical when their names between samples differ with the prefix 'chr'. E.g.
   chr1 vs. 1
 * For bamCoverage and bamCompare, behaviour of scaleFactor was updated such that now, if given in combination
   with the normalization options (normalize to 1x or normalize using RPKM) the given scaleFactor
   will multiply the scale factor computed for the normalization methods.
 * Fixed problem with read pairs labelled as proper pairs by the aligner but that were actually not proper pairs, for
   example because the mates did not face each other. deepTools adds further checks to determine if a read pair is a
   proper pair.
 * Added titles to QC plots (#74)
 * Added --samFlagInclude and --samFlagExclude parameters. This is useful to for example only include forward reads
 * In deeptools2 most of the core code was rewriting to facilitate API usage and for optimization.
