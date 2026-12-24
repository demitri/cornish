from setuptools import find_packages, setup

version = {}
with open('cornish/version.py', encoding='utf-8') as version_file:
    exec(version_file.read(), version)

with open('README.rst', encoding='utf-8') as readme_file:
    readme = readme_file.read()

setup(
    name="cornish",
    version=version['__version__'],
    author="Demitri Muna",
    author_email="demitri@trillianverse.org",
    description="A pure Python interface to the excellent Starlink AST library.",
    long_description=readme,
    long_description_content_type='text/x-rst',
    license="MIT",
    license_files=['LICENSE'],
    classifiers=[
        "Development Status :: 4 - Beta",
        "Intended Audience :: Science/Research",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
        "Programming Language :: Python :: 3.13",
        "Programming Language :: Python :: 3.14",
        "Topic :: Scientific/Engineering :: Astronomy",
    ],
    url="https://github.com/demitri/cornish",
    project_urls={
        "Documentation": "https://cornish.readthedocs.io/",
        "Source Code": "https://github.com/demitri/cornish",
        "Changelog": "https://github.com/demitri/cornish/blob/master/CHANGELOG.md",
        "Issues": "https://github.com/demitri/cornish/issues",
    },
    install_requires=[
        # 4.2.0 reports wrong bounds for a polygon; 4.3.1 is the oldest verified
        'starlink-pyast>=4.3.1',
        # hard dependencies of the bridge module; astropy 7 is the verified
        # floor and itself sets the effective python floor of 3.11
        'numpy>=2.0',
        'astropy>=7.0',
    ],
    packages=find_packages(include=["cornish", "cornish.*"]),
    # read at runtime via importlib.resources, so they must ship in the wheel
    package_data={
        "cornish.plot.data": ["*.json"],
        "cornish.view": ["static/*"],     # no __init__.py in static/, so not a package
    },
    python_requires='>=3.11',  # StrEnum (cornish.enums); astropy >= 7 requires it too
)
