# Changelog

## [1.6.1](https://github.com/maxplanck-ie/BigRedButton/compare/v1.6.0...v1.6.1) (2026-12-10)


### Documentation

* updating documentation for installation ([#209](https://github.com/maxplanck-ie/BigRedButton/issues/209)) ([b096b73](https://github.com/maxplanck-ie/BigRedButton/commit/b096b73d4192a94e4829c39ee0a5d8e30bb09c0e))

## [1.6.0](https://github.com/maxplanck-ie/BigRedButton/compare/v1.5.0...v1.6.0) (2026-12-03)


### Features

* **multiome:** pair GEX and ATAC across flowcells and Aviti instruments ([1a70157](https://github.com/maxplanck-ie/BigRedButton/commit/1a7015794103a56ed6ed9271cc6fa68903427d54)), closes [#201](https://github.com/maxplanck-ie/BigRedButton/issues/201)

## [1.5.0](https://github.com/maxplanck-ie/BigRedButton/compare/v1.4.0...v1.5.0) (2026-12-03)


### Features

* **ET:** parse 10x cellranger metrics for scRNA ([#204](https://github.com/maxplanck-ie/BigRedButton/issues/204)) ([9770d00](https://github.com/maxplanck-ie/BigRedButton/commit/9770d00d1aac0a96e808ae80303f2ee9263e4ca1))
* **ET:** send RELACS stats at library level only ([#203](https://github.com/maxplanck-ie/BigRedButton/issues/203)) ([0a3cea3](https://github.com/maxplanck-ie/BigRedButton/commit/0a3cea39bcc5e23d017cb8c22c144dfcbd89eeb1))


### Bug Fixes

* keep Aviti flowcell id whole when querying and posting to Parkour ([#207](https://github.com/maxplanck-ie/BigRedButton/issues/207)) ([82cff82](https://github.com/maxplanck-ie/BigRedButton/commit/82cff824bbbf6b0c97414a2b1cd01de1dbc8bc98))

## [1.4.0](https://github.com/maxplanck-ie/BigRedButton/compare/v1.3.3...v1.4.0) (2026-12-02)


### Features

* **email:** show project number and bare genome build in finished table ([#199](https://github.com/maxplanck-ie/BigRedButton/issues/199)) ([aded68d](https://github.com/maxplanck-ie/BigRedButton/commit/aded68d597e3e4227257358fee14d15b8beeefe8))

## [1.3.3](https://github.com/maxplanck-ie/BigRedButton/compare/v1.3.2...v1.3.3) (2026-11-28)


### Bug Fixes

* **ET:** match multiQC flagstat rows with a .markdup sample suffix ([#197](https://github.com/maxplanck-ie/BigRedButton/issues/197)) ([d48170d](https://github.com/maxplanck-ie/BigRedButton/commit/d48170d339a8989fb5b4dba6bf182437efb0c283))

## [1.3.2](https://github.com/maxplanck-ie/BigRedButton/compare/v1.3.1...v1.3.2) (2026-11-25)


### Bug Fixes

* **ET:** send weighted library-level values for RELACS ([888da7f](https://github.com/maxplanck-ie/BigRedButton/commit/888da7fd90de639fecbec776c0cf7971c0a20e7d))

## [1.3.1](https://github.com/maxplanck-ie/BigRedButton/compare/v1.3.0...v1.3.1) (2026-11-24)


### Bug Fixes

* **ET:** send no value instead of 0 when a statistic cannot be computed ([#193](https://github.com/maxplanck-ie/BigRedButton/issues/193)) ([0a0b934](https://github.com/maxplanck-ie/BigRedButton/commit/0a0b93460d1906a275de78ddbe5f332b4022bf1a))

## [1.3.0](https://github.com/maxplanck-ie/BigRedButton/compare/v1.2.0...v1.3.0) (2026-11-23)


### Features

* **ET:** keep the values that can be read when a sample's stats are broken ([#190](https://github.com/maxplanck-ie/BigRedButton/issues/190)) ([253361c](https://github.com/maxplanck-ie/BigRedButton/commit/253361cae86bec89dfa3b1c18edf49c4ae57c1fc))
* **ET:** read peak QC from MACS2 when there is no MACS2_QC ([#189](https://github.com/maxplanck-ie/BigRedButton/issues/189)) ([d80911f](https://github.com/maxplanck-ie/BigRedButton/commit/d80911f86868e4780903b13f0a28b849f281561c))
* **ET:** send fragment and Hi-C stats, harden stats file parsing ([#188](https://github.com/maxplanck-ie/BigRedButton/issues/188)) ([30a8c77](https://github.com/maxplanck-ie/BigRedButton/commit/30a8c77f3b5331638ac879d8d2cb75f91c3a711b))

## [1.2.0](https://github.com/maxplanck-ie/BigRedButton/compare/v1.1.0...v1.2.0) (2026-11-10)


### Features

* **ET:** send peak QC (peak_count, frip, peak_genome_coverage) for ChIP, CUT&Tag/CUT&Run and ATAC ([#184](https://github.com/maxplanck-ie/BigRedButton/issues/184)) ([285aa8c](https://github.com/maxplanck-ie/BigRedButton/commit/285aa8ce51f266c73d015f1a872a93b64ea63e27))

## [1.1.0](https://github.com/maxplanck-ie/BigRedButton/compare/v1.0.2...v1.1.0) (2026-11-09)


### Features

* support xSCAR-seq analysis type ([#182](https://github.com/maxplanck-ie/BigRedButton/issues/182)) ([b2f0290](https://github.com/maxplanck-ie/BigRedButton/commit/b2f0290b13e10d2d2e03185c67f8ae4788c1d859))

## [1.0.2](https://github.com/maxplanck-ie/BigRedButton/compare/v1.0.1...v1.0.2) (2026-11-03)


### Bug Fixes

* read optical duplicates from splitFastq's .metrics output ([#178](https://github.com/maxplanck-ie/BigRedButton/issues/178)) ([91c9eae](https://github.com/maxplanck-ie/BigRedButton/commit/91c9eae1717a219c7db177a0c98b66c150be1255))

## [1.0.1](https://github.com/maxplanck-ie/BigRedButton/compare/v1.0.0...v1.0.1) (2026-11-01)


### Bug Fixes

* handle lane-split flowcells and run 10x Multiome with cellranger-arc ([#174](https://github.com/maxplanck-ie/BigRedButton/issues/174)) ([2d1c29b](https://github.com/maxplanck-ie/BigRedButton/commit/2d1c29b0d9f7ca2afe5cc84494db1cb9138c1d3c))

## [1.0.0](https://github.com/maxplanck-ie/BigRedButton/compare/v0.9.3...v1.0.0) (2026-10-22)


### ⚠ BREAKING CHANGES

* resolve PI group directory via Parkour deliver_to only, failing loudly on lookup errors ([#142](https://github.com/maxplanck-ie/BigRedButton/issues/142))

### Features

* resolve PI group directory via Parkour deliver_to only, failing loudly on lookup errors ([#142](https://github.com/maxplanck-ie/BigRedButton/issues/142)) ([70cdc13](https://github.com/maxplanck-ie/BigRedButton/commit/70cdc134ea1aa1eecaa9538f48fa008eec84409b))

## [0.9.3](https://github.com/maxplanck-ie/BigRedButton/compare/v0.9.2...v0.9.3) (2026-09-28)


### Bug Fixes

* don't crash BigRedButton when the config-repo git check times out ([#166](https://github.com/maxplanck-ie/BigRedButton/issues/166)) ([07c79d4](https://github.com/maxplanck-ie/BigRedButton/commit/07c79d4bc48ff1c9540e7849bd6a377af2f99d71))

## [0.9.2](https://github.com/maxplanck-ie/BigRedButton/compare/v0.9.1...v0.9.2) (2026-09-12)


### Bug Fixes

* RELACS demux crash on single-end reads + mate-2 header bug, raise BRB coverage 88%-&gt;94% ([#159](https://github.com/maxplanck-ie/BigRedButton/issues/159)) ([a99e1d2](https://github.com/maxplanck-ie/BigRedButton/commit/a99e1d21fcd021c22c07d937ffad20cd10a5e4db))

## [0.9.1](https://github.com/maxplanck-ie/BigRedButton/compare/v0.9.0...v0.9.1) (2026-09-11)


### Bug Fixes

* widen crash-restart test timing budgets for coverage runs ([50bc667](https://github.com/maxplanck-ie/BigRedButton/commit/50bc66720fc2630a4ed57ca93aba44b094fca452))

## [0.9.0](https://github.com/maxplanck-ie/BigRedButton/compare/v0.8.2...v0.9.0) (2026-09-11)


### Features

* report live git version and gate on uncommitted config files ([#156](https://github.com/maxplanck-ie/BigRedButton/issues/156)) ([3ca3bd4](https://github.com/maxplanck-ie/BigRedButton/commit/3ca3bd41141a00bda5d164efd9f726e7d36128a0))

## [0.8.2](https://github.com/maxplanck-ie/BigRedButton/compare/v0.8.1...v0.8.2) (2026-09-07)


### Bug Fixes

* key off-species org_map on Parkour Organism.label ([#152](https://github.com/maxplanck-ie/BigRedButton/issues/152)) ([326cd23](https://github.com/maxplanck-ie/BigRedButton/commit/326cd23a935040347aaa511b1b4068f9b103b1a6))

## [0.8.1](https://github.com/maxplanck-ie/BigRedButton/compare/v0.8.0...v0.8.1) (2026-08-31)


### Bug Fixes

* route Aviti samba QC copies to their machine's own facility folder ([#149](https://github.com/maxplanck-ie/BigRedButton/issues/149)) ([382f5bc](https://github.com/maxplanck-ie/BigRedButton/commit/382f5bce07aaf229a8d5fb08730acf6fa7767420))

## [0.8.0](https://github.com/maxplanck-ie/BigRedButton/compare/v0.7.1...v0.8.0) (2026-08-31)


### Features

* Dispatch a flowcell's library-groups concurrently through a bounded thread pool ([#145](https://github.com/maxplanck-ie/BigRedButton/issues/145)) ([061c90a](https://github.com/maxplanck-ie/BigRedButton/commit/061c90a7bb8169caba8161f5653dfd24bdbf431b))

## [0.7.1](https://github.com/maxplanck-ie/BigRedButton/compare/v0.7.0...v0.7.1) (2026-08-24)


### Bug Fixes

* nest aviti scanning, output, and logs under the matching serial-ID subdir ([#143](https://github.com/maxplanck-ie/BigRedButton/issues/143)) ([827bb51](https://github.com/maxplanck-ie/BigRedButton/commit/827bb51db3759f0bdefda7804f20d952968f1f65))

## [0.7.0](https://github.com/maxplanck-ie/BigRedButton/compare/v0.6.0...v0.7.0) (2026-08-12)


### Features

* process external RELACS ChIP-Seq and fix RELACS QC-sharing bugs ([#137](https://github.com/maxplanck-ie/BigRedButton/issues/137)) ([9a9d932](https://github.com/maxplanck-ie/BigRedButton/commit/9a9d932ac2de721062b43cd6b9bf39b3ced8ded3))

## [0.6.0](https://github.com/maxplanck-ie/BigRedButton/compare/v0.5.0...v0.6.0) (2026-08-11)


### Features

* add install_brb.sh for versioned conda env installs from tags ([#138](https://github.com/maxplanck-ie/BigRedButton/issues/138)) ([05ca608](https://github.com/maxplanck-ie/BigRedButton/commit/05ca6082a0b44fb7cbf9a2e4cf256bef5aa47c9f))

## [0.5.0](https://github.com/maxplanck-ie/BigRedButton/compare/v0.4.1...v0.5.0) (2026-08-10)


### Features

* Add -s/--sequencer to restrict polling to one platform's baseData/logPath ([#134](https://github.com/maxplanck-ie/BigRedButton/issues/134)) ([0782d96](https://github.com/maxplanck-ie/BigRedButton/commit/0782d96ade6faaecbea3b15d8581419a5f5ba1b0))

## [0.4.1](https://github.com/maxplanck-ie/BigRedButton/compare/v0.4.0...v0.4.1) (2026-07-23)


### Bug Fixes

* Scope Aviti detection glob to the current run directory ([#129](https://github.com/maxplanck-ie/BigRedButton/issues/129)) ([e164d4d](https://github.com/maxplanck-ie/BigRedButton/commit/e164d4d6a1bf08329414d99500d7acc03371a721))

## [0.4.0](https://github.com/maxplanck-ie/BigRedButton/compare/v0.3.0...v0.4.0) (2026-07-06)


### Features

* built-in Levenshtein distance ([#123](https://github.com/maxplanck-ie/BigRedButton/issues/123)) ([46b4ea3](https://github.com/maxplanck-ie/BigRedButton/commit/46b4ea3572cfa84938551fe74b053b6182573929))

## [0.3.0](https://github.com/maxplanck-ie/BigRedButton/compare/v0.2.0...v0.3.0) (2026-06-10)


### Features

* duplication rate 0 for samples irretrievable due to poor naming ([82e7498](https://github.com/maxplanck-ie/BigRedButton/commit/82e749898f7e5d643434f444e44c57e3faa8ccc1))
* duplication rate 0 for samples irretrievable due to poor naming ([#120](https://github.com/maxplanck-ie/BigRedButton/issues/120)) ([82e7498](https://github.com/maxplanck-ie/BigRedButton/commit/82e749898f7e5d643434f444e44c57e3faa8ccc1))

## [0.2.0](https://github.com/maxplanck-ie/BigRedButton/compare/v0.1.0...v0.2.0) (2025-10-27)


### Features

* Added a function to detect the sequencing type (decision maker for subsequent sequencing type check. ([132ce0c](https://github.com/maxplanck-ie/BigRedButton/commit/132ce0c73905efd1ae8423812177c02c0c6045db))
* aviti integration and SAMBA structure update ([#114](https://github.com/maxplanck-ie/BigRedButton/issues/114)) ([132ce0c](https://github.com/maxplanck-ie/BigRedButton/commit/132ce0c73905efd1ae8423812177c02c0c6045db))
* Implemented Aviti flowcell ID recognition and Parkour communication for downstream analysis. ([132ce0c](https://github.com/maxplanck-ie/BigRedButton/commit/132ce0c73905efd1ae8423812177c02c0c6045db))
* Introduced new SAMBA structure for improving data management. ([132ce0c](https://github.com/maxplanck-ie/BigRedButton/commit/132ce0c73905efd1ae8423812177c02c0c6045db))


### Bug Fixes

* Added --snakemakePath option to enable the 10X_snakePipe workflow. ([132ce0c](https://github.com/maxplanck-ie/BigRedButton/commit/132ce0c73905efd1ae8423812177c02c0c6045db))
* Updated adapters for the RELACS pipeline. ([132ce0c](https://github.com/maxplanck-ie/BigRedButton/commit/132ce0c73905efd1ae8423812177c02c0c6045db))

## [0.1.0](https://github.com/maxplanck-ie/BigRedButton/compare/v0.0.15...v0.1.0) (2025-10-06)


### Features

* release please ([#112](https://github.com/maxplanck-ie/BigRedButton/issues/112)) ([21887fe](https://github.com/maxplanck-ie/BigRedButton/commit/21887fed96807f63c41748ded2ffc16ff4b14dd4))


### Bug Fixes

* drop reuse of quote character in f-strings for overall python compatibility ([21887fe](https://github.com/maxplanck-ie/BigRedButton/commit/21887fed96807f63c41748ded2ffc16ff4b14dd4))
