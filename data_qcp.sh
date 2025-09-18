#!/bin/bash
mkdir qc report
fastqc rawfiles/*.fastq.gz -o qcreport

multiqc qcreport/ -o multiqc_report
