# Four temporal perspectives on an automotive case study

This is the repository for the manuscript 'System understanding shapes insights for eco-design: a comparison of four temporal perspectives'. The concepts treated there are demonstrated and discussed based on a case study on automotive plastics, comparing talc-polypropylene to a novel softwood-polypropylene compound. 

From basic descriptions of this case study (found in the `data_input` folder), the notebooks (in the `notebooks` folder) describe how the LCA calculations are conducted. Note that, because we're concerned with concepts which are not widely supported by LCA software, our computational execution of these concepts is not always pretty.

## Recreating full workflow

All of our results can be recreated from scratch using this repository. To do so, however, you need to have [ecoinvent](https://ecoinvent.org/) login information and a [`premise`](https://github.com/polca/premise) decryption key.

In the main directory (i.e., at the same level as this `README.md` file), create an `.env` file that defines the following variables (you can define the folder names however you like):

```
EI_USERNAME = "<MY_USERNAME>"
EI_PASSWORD = "<MY_PASSWORD>"
PREMISE_KEY = "<MY_KEY>"
PY_PATH     =  ../scripts
INPUT_PATH  =  ../data_input
STORE_PATH  =  ../data_store
HIDDEN_PATH =  ../data_store_closed
OUTPUT_PATH =  ../data_results
```

You also need a python environment that has all of the appropriate packages. The `environment.yml` file records the exact details of our environment. If you do not use the same software versions, the results you obtain from this project could deviate in some sense, or the code might not run at all.

Once you have recreated our environment and created an `.env` file, you can run each notebook in sequence to recreate the full workflow. Note that `02.02_construct_scenarios.ipynb` is current configured for the partial workflow, so you'll have to change some variables, as you'll see explained in that notebook.

## Recreating partial workflow

Recreating the full workflow takes quite a while (in our case, >20 hours). From the `.pkl` files we provide, it's possible to explore the results notebooks (numbered `02.01` and `02.02`) without having to run any previous notebooks. You will still need a `.env` file and appropriate environment, as you would for the full workflow, but you can skip the creation of databases and the execution of LCA calculations.

## Locating figure data

In this repository, the created figures are all stored in the `data_results` folder. There, you can find each figure as `.png` and `.pdf` files, with the data that's presented included in one or more `.csv` files. Typically, a `.csv` file only records data for a single figure panel, with its file name indicating which one. So, `[figure_name]_0.csv` has the data corresponding to panel A of `[figure_name].png`, `[figure_name]_1.csv` has the data for panel B, and so on.