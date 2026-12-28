# The three GATK 4 versions that the variant callers use, in one small image:
#   /opt/gatk-4.1.2.0/gatk   docm_gatk_haplotype_caller.wdl
#   /opt/gatk-4.1.8.1/gatk   gatk_haplotype_caller.wdl
#   /opt/gatk-4.2.3.0/gatk   mutect.wdl
#
# The jars and launcher scripts are copied unchanged from the Broad's images, so
# results stay the same. What is left out is mostly their Python (conda)
# environment, plus R: GATK tools that call Python or R (CNNScoreVariants,
# GermlineCNVCaller, plots, ...) do NOT work here.
#
# There is no /gatk/gatk on purpose, so that every caller names its version.
#
# Build:  docker build --platform linux/amd64 -t chrisamiller/gatk-callers-slim:0.1 docker/gatk-callers-slim

FROM broadinstitute/gatk:4.1.2.0@sha256:c0f45677e9af6bba65e7234c33a7447f615febd1217e80ea2231fab69bb350a0 AS v4120
FROM broadinstitute/gatk:4.1.8.1@sha256:8051adab0ff725e7e9c2af5997680346f3c3799b2df3785dd51d4abdd3da747b AS v4181

FROM broadinstitute/gatk:4.2.3.0@sha256:4ef7841d98539268c2b2b8a459fa03ce70df1729a83a0d4afbaafa8f4d1a17a1 AS v4230
# Java 8u242, as in the 4.1.8.1 image; -L because some files link into /etc.
RUN mkdir /out && cp -rL /usr/lib/jvm/java-8-openjdk-amd64/jre /out/jre

FROM ubuntu:18.04@sha256:152dc042452c496007f07ca9127571cb9c29697f42acbfad72324b2bb2e43c98
# libgomp1: multi-threaded pair-HMM. python3: the gatk launcher script.
# samtools, perl and curl: used by the command in mutect.wdl.
RUN apt-get update \
 && apt-get install -y --no-install-recommends ca-certificates curl libgomp1 perl python3-minimal samtools tabix \
 && rm -rf /var/lib/apt/lists/* \
 && ln -s /usr/bin/python3 /usr/local/bin/python
COPY --from=v4230 /out/jre /opt/jre
COPY --from=v4120 /gatk/gatk /gatk/gatk-package-4.1.2.0-local.jar /opt/gatk-4.1.2.0/
COPY --from=v4181 /gatk/gatk /gatk/gatk-package-4.1.8.1-local.jar /opt/gatk-4.1.8.1/
COPY --from=v4230 /gatk/gatk /gatk/gatk-package-4.2.3.0-local.jar /opt/gatk-4.2.3.0/
ENV JAVA_HOME=/opt/jre PATH=/opt/jre/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin
RUN for v in 4.1.2.0 4.1.8.1 4.2.3.0; do \
      /opt/gatk-$v/gatk HaplotypeCaller --version 2>&1 | grep -F "(GATK) v$v" || exit 1; \
    done
