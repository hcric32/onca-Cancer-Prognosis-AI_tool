# PCAWG Consensus Subclonal Reconstruction


This folder contains the ICGC portion of the PCAWG Consensus Subclonal Reconstruction. Download instruction for
TCGA portion of the callsets is also provided here. Please login to access controlled data.

Note the 20170325 versions have since been updated with the newer 20190221 versions.

| file name                                        |  md5sum                          | access      |
|--------------------------------------------------|----------------------------------|-------------|
| 20190221_consensus_subclonal_reconstruction_beta1.icgc.controlled.tar.gz | 85145c7f0400607d21b2c3e3847e6413 | controlled   |
| 20190221_consensus_subclonal_reconstruction_beta1.tcga.controlled.tar.gz | 999f7ab3bc38926bd8197ff1deda98d1 | controlled*   |
| 20190221_consensus_subclonal_reconstruction_beta1_mutccf.icgc.controlled.tar.gz | 39db14bceace29ac869bed7064b443c8 | controlled  |
| 20190221_consensus_subclonal_reconstruction_beta1_mutccf.tcga.controlled.tar.gz | d7f1c9d3d8f1111245ab41eb9268a8e0 | controlled*  |

*: These files are hosted in the Protected Data Cloud (PDC) at University of Chicago, it can be downloaded
using aws cli command line tool. For example: `aws --profile pdc --endpoint-url https://bionimbus-objstore-cs.opensciencedatacloud.org s3 cp s3://pcawg-tcga/subclonal_reconstruction/20190221_consensus_subclonal_reconstruction_beta1.tcga.controlled.tar.gz .`

More details about downloading TCGA portion of the PCAWG data from PDC can be
found here: http://docs.icgc.org/pcawg/data/#download-from-pdc

