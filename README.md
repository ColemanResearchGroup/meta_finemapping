# meta_finemapping
Code for conducting multi-variant fine-mapping on meta-analysed data, using multiple summary LD files 

## Background

Increasingly, meta-analyses are reliant on summary statistics from collaborators who cannot share individual-level data.
For multi-variant fine-mapping (and potentially other applications), population-accurate LD is required.
LD matrices are summary-level data that can be shared without concerns over privacy.
Assessing the meta-analysis requires combining the LD matrices.
This pipeline takes the approach of using a sample-size weighted meta-analysis.

## Dependencies

This pipeline depends on:
    -  (PolyFun)[https://github.com/omerwe/polyfun]
    -  (SuSie)[https://github.com/stephenslab/susieR]
    -  (Finemap)[http://www.christianbenner.com/#]
        -  Only one of FineMap and SuSie is needed, both are installed below
    -  (LDStorev2)[http://www.christianbenner.com/#]
    -  (R)[https://www.r-project.org/]
        -  The initial pass of this pipeline was run in R 3.5.1
	-  This should be robust to later versions of R, but this has not been tested
    -  (Python3)[https://www.anaconda.com/products/distribution]
        -  The intial pass of this pipeline was run in Python 3.8.3
	-  This should be robust to later versions of Python, but this has not been tested

In addition, the pipeline would not exist without the previous work of, amongst others:
    -  Omer Weissbrod and colleagues (PolyFun)
    -  Gao Wang and colleagues (SuSie)
    -  Christian Benner and colleagues (FineMap and LDStore)
    -  Antonio Pardinas and colleagues ((LDMergeFM)[https://github.com/Pintaius/LDmergeFM], which inspired this pipeline)

### Installation of dependencies

```{sh InstallDependencies}

### Get PolyFun

# Clone polyfun from GitHub

git clone https://github.com/omerwe/polyfun

# Change directory to polyfun folder

cd polyfun

### Python is loaded as python3
### Load R

### Download PolyFun Modules to local  - NB: This is running in python 3.7.3

sh ./DownloadPolyFunModules.sh

### Install Ckmeans.1d.dp and Susie

Rscript InstallCkmeansAndSusie.R

### Install FineMap and LDStore2

# Return to origin

cd ..

# Get Finemap

wget http://www.christianbenner.com/finemap_v1.4_x86_64.tgz
tar xvf finemap_v1.4_x86_64.tgz

cd ..

# Get LDStore

wget http://www.christianbenner.com/ldstore_v2.0_x86_64.tgz
tar xzvf ldstore_v2.0_x86_64.tgz

cd ..

### Test PolyFun

cd polyfun
python3 test_polyfun.py

```

```{sh DownloadPolyFunModules.sh}

#    pip3 install --user numpy
#    pip3 install --user scipy
#    pip3 install --user scikit-learn
#    pip3 install --user pandas
#    pip3 install --user tqdm
#    pip3 install --user pyarrow
#    pip3 install --user bitarray
#    pip3 install --user networkx 
#    pip3 install --user pandas-plink
#    pip3 install --user rpy2

```
