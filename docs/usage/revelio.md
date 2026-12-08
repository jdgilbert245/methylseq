# REVELIO masking options

REVELIO always masks bisulfite-influenced bases in each read's sequence. Its `-Q` option additionally sets affected base quality scores to zero. **Quality-score masking is disabled by default**: the default command does not pass `-Q`, so original quality scores are preserved while sequence bases are masked.

To enable quality-score masking, set `ext.quality` to `true` for REVELIO in a custom Nextflow configuration file:

```nextflow
process {
    withName: 'REVELIO' {
        ext.quality = true
    }
}
```

This is a module configuration option, not a pipeline command-line parameter. Other REVELIO command-line options can still be supplied through `ext.args`.

REVELIO runs when variant calling is enabled or when `--save_masked_bam` is set. Its output is used as input to GATK when variant calling is enabled, so enabling quality-score masking can affect downstream variant calling. Evaluate this behavior for your data and analysis.
