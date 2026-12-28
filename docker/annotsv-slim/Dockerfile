# A small version of mgibio/annotsv-cwl:2.1 (7.2 GB) for definitions/tools/annotsv.wdl.
#
# AnnotSV, its annotations and bedtools are copied from the published image, so they are the same
# files. What is left out:
#   - everything for GRCh37 (annotsv.wdl uses the original image for other builds than GRCh38)
#   - the bedtools source, tests and build products, and the compilers
# The GRCh38 genome FASTA (3.2 GB, used only for the GCcontent_left/right columns) is stored
# gzipped. The bedtools wrapper unpacks it to $TMPDIR while "bedtools nuc" runs, which needs 3.2 GB
# of free disk for that moment.
#
#   docker build --platform linux/amd64 -t chrisamiller/annotsv-slim:2.1 docker/annotsv-slim

FROM mgibio/annotsv-cwl:2.1@sha256:529eb4d1466b3a609e75a1fa063f1a56397e72a802eba774c6bd5405a5fb3f3c AS original
RUN mkdir -p /slim/opt/bedtools2/bin && \
    cp -a /opt/bedtools2/bin/bedtools /opt/bedtools2/LICENSE /slim/opt/bedtools2/bin/ && \
    cd /opt && \
    tar -cf - --exclude='*/GRCh37' --exclude='GRCh38_chromFa.fasta' AnnotSV_2.1 | tar -xpf - -C /slim/opt && \
    GC=AnnotSV_2.1/Annotations/BreakpointsAnnotations/GCcontent/GRCh38/GRCh38_chromFa.fasta && \
    gzip -c "$GC" > "/slim/opt/$GC.gz" && \
    gzip -dc "/slim/opt/$GC.gz" | cmp - "$GC" && \
    echo "The sequence is in $(basename $GC).gz; /usr/bin/bedtools unpacks it when needed" > "/slim/opt/$GC"

# The release that the original image was built on, as the copied programs link to its libraries.
FROM ubuntu:xenial@sha256:1f1a2d56de1d604801a9671f301190704c25d604a416f59e03c04f5c6ffee0d6
LABEL description="AnnotSV 2.1 with GRCh38 annotations only"

RUN apt-get update -y && \
    apt-get install -y --no-install-recommends tcl libbz2-1.0 liblzma5 libstdc++6 zlib1g && \
    rm -rf /var/lib/apt/lists/*

COPY --from=original /slim/opt /opt
COPY bedtools-wrapper.sh /usr/bin/bedtools
RUN chmod 755 /usr/bin/bedtools

ENV BEDTOOLS_INSTALL_DIR=/opt/bedtools2 \
    BEDTOOLS_VERSION=2.28.0 \
    ANNOTSV_VERSION=2.1 \
    ANNOTSV=/opt/AnnotSV_2.1 \
    PATH=/opt/AnnotSV_2.1/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin

CMD ["/bin/bash"]
