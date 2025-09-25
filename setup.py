from setuptools import setup, find_packages

setup(
    name="hievi",
    version="0.1.0",
    author="Swapnesh Panigrahi",
    description="HieVi - Leveraging protein Language Models for bacteriophages comparative genomics",
    long_description=open("Readme.md").read(),
    long_description_content_type="text/markdown",
    url="https://github.com/pswapnesh/HieViSearch",
    packages=find_packages(),
    install_requires=[
        "zarr",
        "networkx",
        "faiss-cpu",
        "pandas",
        "scikit-learn",
        "hdbscan",
        "scipy",
        "biopython",
        "torch",
        "numpy",
        "matplotlib",
        "fair-esm @ git+https://github.com/facebookresearch/esm.git"
    ],
    python_requires=">=3.8",
    entry_points={
        "console_scripts": [
            "hievi=hievi:main",
            "hievi-search=hievi_search:main"
        ]
    },
    include_package_data=True,
    package_data={
        "": ["config.json"]
    }
)