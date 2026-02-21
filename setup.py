from setuptools import setup, find_packages

setup(
    name="grass_mass_binary",
    version="0.1",
    packages=find_packages(where="app"),
    package_dir={"": "app"},
    install_requires=[
        "numpy",
        "matplotlib",
        "Pillow",

    ],
)