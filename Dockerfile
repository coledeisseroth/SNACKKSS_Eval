FROM python:3.10
WORKDIR /app
RUN pip install cmapPy==4.0.1
RUN pip install scipy==1.15.2
COPY docker_setup.sh .
CMD bash docker_setup.sh

