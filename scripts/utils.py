import numpy as np
import pandas as pd

def safe_str_contains(series, pattern, **kwargs):
    """
    Helper function that makes it safer & easier to locate a specified entry in a dataframe column. Notice that it uses 'contains' instead of having to be strictly equal.
    """
    return series.astype(str).str.contains(str(pattern), na=False, case=False, **kwargs)

def select_premise_database(df, model, pathway, year):
    """
    Retrieve the name of a database created by premise from the database storage format used here.
    """
    df_selection = df[
        safe_str_contains(df['type'], 'premise')
        & safe_str_contains(df['model'], model)
        & safe_str_contains(df['pathway'], pathway)
        & safe_str_contains(df['year'], year)
        ]
    
    if len(df_selection) == 0:
        raise ValueError(f"No matching database found for {model=}, {pathway=}, {year=}")
    elif len(df_selection) > 1:
        raise ValueError(f"Multiple databases found for {model=}, {pathway=}, {year=}")
    
    return df_selection.iloc[0]['name']

def merge_unique_lists_ordered(lists:list):
    """
    Combine a list of lists into a single list, while (mostly) maintaining the relative order in which list entries appear.
    """
    merged_order = []
    for lst in lists:
        for item in lst:
            if item not in merged_order:
                merged_order.append(item)
    return merged_order

def array_from_list_for_subplots(lst, dim_list, size_other_dim, replace_last=False):
    """
    Creates an empty array with a specific dimension filled with elements from the given list.
    """
    if dim_list not in (0, 1):
        raise ValueError("dim_list must be either 0 (column-wise) or 1 (row-wise).")
    
    shape = (len(lst), size_other_dim) if dim_list == 0 else (size_other_dim, len(lst))
    array = np.empty(shape, dtype=object)  # initialize an empty object array

    # determine index for placement (first or last row/column)
    idx = -1 if replace_last else 0  

    # assign values in the appropriate dimension
    if dim_list == 0:
        array[:, idx] = np.array(lst, dtype=object)  # replace first/last column
    else:
        array[idx, :] = np.array(lst, dtype=object)  # replace first/last row

    return array