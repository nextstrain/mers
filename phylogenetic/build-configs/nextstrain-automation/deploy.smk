"""
This part of the workflow handles automatic deployments of the MERS builds.

Uploads the builds defined as the default outputs of the workflow through
the `all` rule from Snakefile.
"""

rule deploy_all:
    input: *rules.all.input
    output: touch("results/deploy_all.done")
    params:
        deploy_url = config["deploy_url"]
    shell:
        """
        nextstrain remote upload {params.deploy_url} {input}
        """
