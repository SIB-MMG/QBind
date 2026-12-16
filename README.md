# QBind

The ligand-protein interactions constitute the ligand-protein interaction activity of the 3D-BioInfo ELIXIR community.  

This activity aims to create the conditions necessary for developing large-scale, high-quality, and
sustainable datasets of ligand-protein complexes. The project is divided into three pipelines: one for
data related to the complex, one for the protein data, and one for the ligand data.

# Requirements

To run the three pipelines, you need to have installed:
- [Docker](https://docs.docker.com/get-started/get-docker/)
- [Nextflow](https://docs.seqera.io/nextflow/install) version 25.04.4 or above

You also need to create a [Personal Access Token](https://github.com/settings/tokens) with at least "repo", "read:packages", and "user" to access the Docker image.

# Installation

Our Nextflow pipelines run using a docker image. You must have docker installed to run the pipelines.

Run the install bash script to check for Nextflow and Docker, optionally log in to GitHub Container Registry and download the Docker image, and configure the paths used by the pipelines and update script. It also creates the `data` directory and a `change-paths` helper.

<pre>
<code>bash ./install</code>
</pre>

If you do not download the docker image during the installation, you must create a GitHub token for this repository, with read-write:packages permission:
<pre>
<code>echo "$GITHUB_TOKEN" | docker login ghcr.io -u USERNAME --password-stdin</code>
<code>docker pull ghcr.io/sib-mmg/qbind_docker:latest</code>
</pre>

Run the test bash script to check if the pipelines are running correctly.
<pre>
<code>bash ./test/run_test.sh</code>
</pre>

If you want to use slurm for high demanding processes, uncomment <code>label 'slurm_job'</code> lines in [complexes_pipeline.nf](./Complexes/complexes_pipeline.nf) and [proteins_pipeline.nf](./Proteins/proteins_pipeline.nf).

## Usage

The [documentation](./doc/documentation.md) for the pipelines is located in the [doc](./doc) folder.

## Acknowledgments

We gratefully acknowledge ELIXIR and the 3D-BioInfo community for their support and contributions. We would especially like to thank everyone who has actively contributed to the development of the QBind pipelines.

