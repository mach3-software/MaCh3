#To run use:  docker build -t mach3 .
# KS: Get glorious container from Kamil which will work as a base
ARG BASE_IMAGE=kamilskwarczynski/nukamil:alma9root64004

############################
# Stage 1: build
############################
FROM ${BASE_IMAGE} AS mach3_build

ARG MACH3_VERSION
ENV MACH3_VERSION=${MACH3_VERSION:-develop}

ARG CMAKE_OPTIONS
ENV CMAKE_OPTIONS=${CMAKE_OPTIONS:--DMaCh3_PYTHON_ENABLED=ON}

ARG INSTALL_OPTIONS
ENV INSTALL_OPTIONS=${INSTALL_OPTIONS:-"VERBOSE=1"}

ARG REPOSITORY_URL
ENV REPOSITORY_URL=${REPOSITORY_URL:-https://github.com/mach3-software/MaCh3}

ENV MACH3_WORK_DIR=/opt/MaCh3-src
ENV MACH3_INSTALL_DIR=/opt/MaCh3/build/
ENV MACH3_BUILD_DIR=/tmp/mach3-build

# KS: Let's clone MaCh3
RUN --mount=type=ssh \
    git clone ${REPOSITORY_URL} ${MACH3_WORK_DIR} && \
    git -C ${MACH3_WORK_DIR} checkout ${MACH3_VERSION}

# Build out-of-source, install into MACH3_INSTALL_DIR (user CMAKE_OPTIONS come last so they can override)
RUN mkdir -p ${MACH3_BUILD_DIR} ${MACH3_INSTALL_DIR} && \
    cd ${MACH3_BUILD_DIR} && \
    cmake -DCMAKE_INSTALL_PREFIX=${MACH3_INSTALL_DIR} ${CMAKE_OPTIONS} ${MACH3_WORK_DIR} && \
    make ${INSTALL_OPTIONS} && make install

ENV MaCh3_ROOT=${MACH3_INSTALL_DIR}
ENV PATH=${MaCh3_ROOT}/bin:${PATH} \
    LD_LIBRARY_PATH=${MaCh3_ROOT}/lib:${LD_LIBRARY_PATH}

# Build pyMaCh3 as a wheel (installed in the final stage)
WORKDIR ${MACH3_WORK_DIR}
RUN pip wheel --no-cache-dir --no-deps -w /wheels .

############################
# Stage 2: final image
############################
FROM ${BASE_IMAGE}

LABEL maintainer="The MaCh3 Collaboration"
LABEL website="https://mach3-software.github.io/MaCh3/"
LABEL compiler="GNU 11.5.0"
LABEL root_version="v6.40.04"
LABEL python_version="v3.12.16"
LABEL org.opencontainers.image.description="Official MaCh3 container"

ARG MACH3_VERSION
ENV MACH3_VERSION=${MACH3_VERSION:-develop}

ENV MACH3_INSTALL_DIR=/opt/MaCh3/build/

# Only the installed files, no source and no build tree
COPY --from=mach3_build /opt/MaCh3/build/ ${MACH3_INSTALL_DIR}

# KS: Need to set them here, otherwise container using this container will not be able to find MaCh3
ENV MaCh3_ROOT=${MACH3_INSTALL_DIR}
ENV PATH=${MaCh3_ROOT}/bin:${PATH} \
    LD_LIBRARY_PATH=${MaCh3_ROOT}/lib:${LD_LIBRARY_PATH}

# pip install pyMaCh3 from the prebuilt wheel (bind mount, so the wheel isn't stored in a layer)
RUN --mount=type=bind,from=mach3_build,source=/wheels,target=/wheels \
    pip install --no-cache-dir /wheels/*.whl

# Start from MaCh3 install dir
WORKDIR ${MACH3_INSTALL_DIR}
