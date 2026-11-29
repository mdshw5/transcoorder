from setuptools import setup
from io import open
import sys

install_requires = [
    'six', 'setuptools >= 0.7', 'gffutils', 'simplesam', 'pyfaidx', 'tqdm'
]
if sys.version_info[0] == 2 and sys.version_info[1] == 6:
    install_requires.extend(['argparse'])


def get_version(string):
    """ Parse the version number variable __version__ from a script. """
    import re
    version_re = r"^__version__ = ['\"]([^'\"]*)['\"]"
    version_str = re.search(version_re, string, re.M).group(1)
    return version_str


setup(
    name='transcoorder',
    provides='transcoorder',
    version=get_version(
        open('transcoorder/__init__.py', encoding='utf-8').read()),
    author='Matthew Shirley',
    author_email='mdshw5@gmail.com',
    url='http://mattshirley.com',
    description=
    'transcoorder: translate transcriptome coordinates to genomic coordinates',
    long_description=open('README.md', encoding='utf-8').read(),
    license='MIT',
    packages=['transcoorder'],
    install_requires=install_requires,
    extras_require={'test': ['pytest']},
    python_requires='>=3.7',
    entry_points={'console_scripts': ['transcoord = transcoorder.cli:main']},
    classifiers=[
        "License :: OSI Approved :: MIT License", "Environment :: Console",
        "Intended Audience :: Science/Research", "Natural Language :: English",
        "Operating System :: Unix", "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.7",
        "Programming Language :: Python :: 3.8",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
        "Topic :: Scientific/Engineering :: Bio-Informatics"
    ])
