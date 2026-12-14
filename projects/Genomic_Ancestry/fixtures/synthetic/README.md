# Synthetic downstream integration fixture

Every sample ID, population label, count, contamination estimate and coordinate
here is invented. No individual genomic records or real-population estimates
are included. Ten reference points form two separated clouds, DEMO_A and DEMO_B;
the five-neighbor classifier must assign demo_a to DEMO_A and demo_b to DEMO_B.
The .V rows are reversed relative to population metadata to exercise ID alignment.
The two ancestry files exercise wide and vertical VerifyBamID2-style layouts.
They are fabricated file-format examples, not output from an executed CRAM job.

`expected/` holds the four expected tables (compared numerically with 1e-12
absolute/relative tolerance) and the list of four expected PNG plots. The plots
show the two reference clouds and study samples in PC1/PC2, PC2/PC3, PC3/PC4 and
PC1/PC2/PC3. Tests decode every PNG, require dimensions of at least 1000 pixels
on each axis and nonblank image variation; image hashes are not compared across
platform-specific fonts. CI uploads the actual tables and plots for inspection.
The second workflow invocation must be a no-op. This is downstream integration
and does not validate VerifyBamID2, real reference compatibility, cohort accuracy
or clinical suitability.
