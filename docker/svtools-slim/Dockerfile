# The part of mgibio/basespace_chromoseq:v12 (6.8 GB) that
# definitions/tools/filter_sv_vcf_blocklist_bedpe.wdl uses: svtools 0.4.0, bedtools 2.27.0 and
# htslib 1.9 (bgzip, tabix), at the same paths.
#
# The programs are copied from the published image, so they are the same files. Dropped from the
# svtools environment: pip, headers, static libraries, sanitizer libraries, and the MKL variants
# for other threading layers and for Xeon Phi. The MKL kernels for the usual CPUs all stay.
#
#   docker build --platform linux/amd64 -t chrisamiller/svtools-slim:0.4.0 docker/svtools-slim

FROM mgibio/basespace_chromoseq:v12@sha256:d85d5d05e9708cdc82a4ba7b14f8b7efbd20582108c4283c0fea339d523d671f AS original
RUN mkdir -p /slim/opt/conda/envs /slim/usr/local/bedtools2/bin && \
    cp -a /opt/htslib /slim/opt/ && \
    cp -a /usr/local/bedtools2/bin/bedtools /slim/usr/local/bedtools2/bin/ && \
    cp -a /opt/conda/envs/python2 /slim/opt/conda/envs/ && \
    cd /slim/opt/conda/envs/python2 && \
    rm -rf include share/man man compiler_compat conda-meta lib/*.a \
        lib/python2.7/test lib/python2.7/site-packages/pip lib/python2.7/site-packages/pip-*  \
        lib/libasan.so* lib/libtsan.so* lib/liblsan.so* lib/libubsan.so* \
        lib/libmkl_pgi_thread.so lib/libmkl_tbb_thread.so lib/libmkl_gnu_thread.so \
        lib/libmkl_*ilp64.so lib/libmkl_scalapack_* lib/libmkl_blacs_* \
        lib/libmkl_avx512_mic.so lib/libmkl_vml_avx512_mic.so && \
    find lib/python2.7/site-packages -type d -name tests -prune -exec rm -rf {} + && \
    rm -rf /slim/opt/htslib/include /slim/opt/htslib/lib/*.a

# The release that the original image was built on, as the copied programs link to its libraries.
FROM ubuntu:xenial@sha256:1f1a2d56de1d604801a9671f301190704c25d604a416f59e03c04f5c6ffee0d6
LABEL description="svtools 0.4.0, bedtools 2.27.0 and htslib 1.9"

RUN apt-get update -y && \
    apt-get install -y --no-install-recommends libbz2-1.0 libcurl3 liblzma5 libstdc++6 zlib1g ca-certificates && \
    rm -rf /var/lib/apt/lists/*

COPY --from=original /slim /
RUN ln -s /opt/htslib/bin/tabix /usr/bin/tabix && \
    ln -s /opt/htslib/bin/bgzip /usr/bin/bgzip && \
    ln -s /usr/local/bedtools2/bin/bedtools /usr/local/bin/bedtools && \
    ln -s /opt/conda/envs/python2/bin/svtools /usr/local/bin/svtools && \
    svtools --help > /dev/null && bedtools --version && bgzip --version

ENV HTSLIB_INSTALL_DIR=/opt/htslib

CMD ["/bin/bash"]
