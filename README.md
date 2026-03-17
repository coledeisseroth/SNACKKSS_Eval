# SNACKKSS_Eval
Evaluation of SNACKKSS in identifying regulatory relationships, compared to permutations of it and other approaches.
The DockerFile is meant to be used AFTER doing the following:
1. In corpora/ConnectivityMap, acquire the needed files from clue.io, as stipulated in the BUILD.sh script
2. In corpora/SNACKKSS, acquire the needed files from the SNACKKSS pipeline, as stipulated in the BUILD.sh script


### You can build and run a Docker image for this pipeline as follows:

docker build -t snackkss-eval-pipeline .

docker save -o snackkss-eval-pipeline.tar snackkss-eval-pipeline

docker run -v $(pwd)/:/app/ snackkss-eval-pipeline

# Licensing and disclaimer

SNACKKSS provides no warranty whatsoever for how its predictions are used. Furthermore, it should never be used to guide medical decision-making. SNACKKSS is licensed under the Creative Commons License v4.0.

https://creativecommons.org/licenses/by/4.0/
