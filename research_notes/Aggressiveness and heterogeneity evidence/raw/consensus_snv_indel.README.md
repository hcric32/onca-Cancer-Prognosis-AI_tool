# PCAWG Consensus Callsets for SNV/Indel


This folder contains the ICGC portion of the PCAWG consensus callsets for SNV/Indel. Download instruction for
TCGA portion of the callsets is also provided here. Please login to access controlled data.

| file name                                        |  md5sum                          | access      |
|--------------------------------------------------|----------------------------------|-------------|
| final_consensus_snv_indel_passonly_icgc.public.tgz | 8eadd84f5770bd8826fca263483dba8c | open        |
| final_consensus_snv_indel_icgc.controlled.tgz    | f22fb89683ec04c969a2da9136775164 | controlled  |
| final_consensus_snv_indel_tcga.controlled.tgz    | cc18938fd676caa6bccbd9ba46bfb3e5 | controlled* |
| final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz        | 009b9f88ec10d07cf826174c3dea5b78 | open |
| final_consensus_passonly.snv_mnv_indel.tcga.controlled.maf.gz    | a7f054a45e0ec4eab83cfe22b9adee73 | controlled** |

*: This file is hosted in the Protected Data Cloud (PDC) at University of Chicago, it can be downloaded using: `aws --profile pdc --endpoint-url https://bionimbus-objstore-cs.opensciencedatacloud.org s3 cp s3://pcawg-tcga/consensus_snv_indel/final_consensus_snv_indel_tcga.controlled.tgz .`
**: This file is hosted in the Protected Data Cloud (PDC) at University of Chicago, it can be downloaded using: `aws --profile pdc --endpoint-url https://bionimbus-objstore-cs.opensciencedatacloud.org s3 cp s3://pcawg-tcga/consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.tcga.controlled.maf.gz .`

More details about downloading TCGA portion of the PCAWG data from PDC can be
found here: http://docs.icgc.org/pcawg/data/#download-from-pdc
