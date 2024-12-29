# Use the R base image
FROM rocker/r-ver:4.4.2

# Install necessary Linux libraries for R packages
RUN apt-get update && apt-get install -y \
    libxml2-dev \
    libssl-dev \
    libcurl4-openssl-dev \
    libxt-dev \
    gfortran \
    && apt-get clean

# Set environment variables for R libraries
ENV R_LIBS=/usr/local/lib/R/site-library

# Copy the R scripts and SLURM files into the container
COPY . /project

# Set the working directory
WORKDIR /project

# Install R packages
RUN Rscript InstallPackages.R
