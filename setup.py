import setuptools

with open("README.md", "r") as fh:
    long_description = fh.read()

setuptools.setup(
    name="apscale_nanopore", # Replace with your own username
    version="2.2.0",
    author="Till-Hendrik Macher",
    author_email="macher@uni-trier.de",
    description="Advanced Pipeline for Simple yet Comprehensive AnaLysEs of DNA metabarcoding data - Nanopore application",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://github.com/TillMacher/apscale_nanopore",
    packages=setuptools.find_packages(),
    license='MIT',
    install_requires=[
                    'biopython >= 1.85',
                    'cutadapt >= 5.0',
                    'joblib >= 1.4.2',
                    'ete3 >= 3.1.3',
                    'numpy >= 1.26.4',
                    'pandas >= 2.2.3',
                    'openpyxl >= 3.1.5',
                    'pyarrow >= 19.0.0',
                    'xmltodict >= 0.14.2',
                    'plotly >= 6.1.1',
                    'tqdm >= 4.67.1',
                    # Taxonomic assignment
                    'apscale_blast >= 3.0.2',
                    # APSCALE-blast 3 imports these packages, but does not install them (yet)
                    'pygbif >= 0.6.4',
                    'pycountry >= 24.6.1',
                    'boldigger3 >= 3.0.3',
                    'lxml_html_clean >= 0.4.2',
                    'stqdm >= 0.0.5',
                    # GUI
                    'streamlit >= 1.48.1',
                    'playwright >= 1.54.0',
                    'update-checker >= 0.18.0',
                    'pywebview >= 6.2', # own APSCALE-Nanopore window with APSCALE-Nanopore icon (Windows: Edge WebView2, macOS: WebKit; Linux: needs pywebview[qt], otherwise the browser is used)
                ],
    include_package_data=True,
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
    ],
    python_requires='>=3.10',
    entry_points={
        "console_scripts": [
            "apscale_nanopore = apscale_nanopore.__main__:main",
        ]
    },
)

