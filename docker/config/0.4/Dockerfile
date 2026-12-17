FROM debian:trixie-slim
SHELL ["/bin/bash", "-c"]

RUN apt-get update && \
    apt-get -y install --no-install-recommends \
        python3 \
        python3-pip \
        python3-venv

RUN python3 -m venv /software/python
ENV PATH=/software/python/bin:$PATH

RUN python -m pip install --upgrade pip && \
    python -m pip install numpy==2.5.5 && \
    python -m pip install pandas==3.1.2 && \
    python -m pip install XlsxWriter==3.3.5

RUN apt-get -qq -y autoremove && \
    apt-get clean && \
    rm -rf /var/lib/apt/lists/* /var/log/dpkg.log


ADD https://raw.githubusercontent.com/lilab-bcb/cumulus/master/docker/config/check_uri.py /software
RUN chmod a+rx /software/check_uri.py
