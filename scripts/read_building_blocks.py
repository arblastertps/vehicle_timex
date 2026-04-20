import numpy as np
import pandas as pd
import lci_parameters as lci

class RBBGetResults:
    def __init__(self, ref_component, component, filler_mf, bb_df):
        """
        background_year can be an integer or 'dynamic'
        foreground_year can be an integer or 'dynamic'

        if mosaic_start is not None (it's expected to then be the starting year, as integer), a dynamic timeline will be constructed based on this year
        note that it is meaningless to do this unless one or both of background_year and foreground_year are 'dynamic'
        """
        # determine mass difference with reference component
        self.component = component
        self.filler_mf = filler_mf
        self.bb_df = bb_df.copy()

        mass_difference = self.calculate_mass_difference(ref_component)
        self.mass_difference = mass_difference
        
    def calculate_mass_difference(self, ref_component):
        # this function rests on the assumption that the component has a consistent filler mass fraction across scenarios
        df = self.bb_df.copy()
        ref_masses = df.loc[df['component - label'] == ref_component]['component - mass'].to_numpy()
        (np.isclose(ref_masses[0],ref_masses)).all() # check that only a single mass is returned
        ref_mass = ref_masses[0]

        masses = df.loc[(df['component - filler w%'] == self.filler_mf) & (df['component - label'] == self.component)]['component - mass'].to_numpy()
        (np.isclose(masses[0],masses)).all() # check that only a single mass is returned
        mass = masses[0]

        return mass - ref_mass

    def create_timeline(self, years, db_years, mapping_years, background_year='dynamic', foreground_year='dynamic', mosaic_start=None):
        self.background_year = background_year
        self.foreground_year = foreground_year
        self.mosaic_start = mosaic_start

        if self.mosaic_start is None:
            # create timelines covering all years
            inflow_timeline = [lci.inflow_in_year(y) for y in years]
            outflow_timeline = [lci.outflow_in_year(y) for y in years]
            use_timeline = [lci.demand_use_in_year(lci.stock_in_year(y), self.mass_difference) for y in years]

            # normalise timelines to the lifecycle of 1 component, based on inflow
            inflow_total = sum(inflow_timeline)
            inflow_timeline = [i/inflow_total for i in inflow_timeline]
            outflow_timeline = [i/inflow_total for i in outflow_timeline]
            use_timeline = [i/inflow_total for i in use_timeline]
        else:
            # create timeline (which should still cover all years)
            # no need to normalise it in this case, as the timeline was constructed for 1 component by definition
            y_m = self.mosaic_start
            inflow_timeline = [lci.mosaic_inflow(y, y_m) for y in years]
            outflow_timeline = [lci.mosaic_outflow(y, y_m) for y in years]
            use_timeline = [lci.demand_use_in_year(lci.mosaic_stock(y, y_m), self.mass_difference) for y in years]

        # add the individual timelines created above to a single DataFrame
        timeline_df = pd.DataFrame({
            'timeline year': years,
            'demand before use': inflow_timeline,
            'demand after use': outflow_timeline,
            'demand use': use_timeline,
        })

        # reduce timeline to years included in mapping_years by partitioning other years to adjacent ones
        reduced = {
            'demand before use': {y: 0.0 for y in mapping_years},
            'demand after use': {y: 0.0 for y in mapping_years},
            'demand use': {y: 0.0 for y in mapping_years},
        }

        for i, year in enumerate(years):
            # if year is before first mapping year
            if year <= mapping_years[0]:
                reduced['demand before use'][mapping_years[0]] += inflow_timeline[i]
                reduced['demand after use'][mapping_years[0]] += outflow_timeline[i]
                reduced['demand use'][mapping_years[0]] += use_timeline[i]

            # if year is after last mapping year
            elif year >= mapping_years[-1]:
                reduced['demand before use'][mapping_years[-1]] += inflow_timeline[i]
                reduced['demand after use'][mapping_years[-1]] += outflow_timeline[i]
                reduced['demand use'][mapping_years[-1]] += use_timeline[i]

            else:
                # find position where year would be inserted
                j = np.searchsorted(mapping_years, year) - 1
                y0, y1 = mapping_years[j], mapping_years[j + 1]
                
                # linear weights based on distance
                total_span = y1 - y0
                w1 = (y1 - year) / total_span
                w2 = (year - y0) / total_span
                
                reduced['demand before use'][y0] += inflow_timeline[i] * w1
                reduced['demand before use'][y1] += inflow_timeline[i] * w2
                
                reduced['demand after use'][y0] += outflow_timeline[i] * w1
                reduced['demand after use'][y1] += outflow_timeline[i] * w2
                
                reduced['demand use'][y0] += use_timeline[i] * w1
                reduced['demand use'][y1] += use_timeline[i] * w2

        # with the reduced timeline, we create a DataFrame with two additional columns: 'background year' and 'foreground year'; the values in these columns must occur in db_years
        timeline_df = pd.DataFrame(reduced).rename_axis('timeline year').reset_index()
  
        # make a dictionary to map mapping_years to the nearest db_years year
        db_years_array = np.array(db_years)
        year_mapping = {}
        for y in mapping_years:
            distances = np.abs(db_years_array - y)
            year_mapping[y] = db_years_array[np.argmin(distances)]
        
        # map years according to the temporal set-up assigned
        if self.background_year == 'dynamic':
            timeline_df['background year'] = timeline_df['timeline year'].map(year_mapping)
        else:
            timeline_df['background year'] = year_mapping[self.background_year]

        if self.foreground_year == 'dynamic':
            timeline_df['foreground year'] = timeline_df['timeline year'].map(year_mapping)
        else:
            timeline_df['foreground year'] = year_mapping[self.foreground_year]
        
        self.timeline = timeline_df.set_index('timeline year')

        return self.timeline
    

    
    def execute_timeline(self, bb_df_prefiltered, method_series):
        method_family = method_series['family']
        method_impact = method_series['impact category']

        timeline = self.timeline
        results_list = []
        results_messy_list = []

        # group by year combination and demand values to save time
        group_cols = ['background year', 'foreground year', 'demand before use', 'demand after use', 'demand use']
        year_groups = timeline.groupby(group_cols)

        # process each unique year combination once
        for group_key, group_years in year_groups:
            bg_year, fg_year, demand_before, demand_after, demand_use = group_key

            # filter building blocks; assumes that the full DataFrame has been pre-filtered to only include the correct scenario
            filter_key = (method_family, method_impact, bg_year, fg_year)
            df_filtered = bb_df_prefiltered.loc[filter_key]

            # scale demands
            stage_to_demand = df_filtered['stage - label'].map({
                'before use': demand_before,
                'after use': demand_after,
                'use': demand_use
            })
            
            df_scaled = df_filtered.copy()
            df_scaled['result - value'] = df_filtered['result - value'] * stage_to_demand
            df_scaled['timeline - fu value'] = df_filtered['building block - fu value'] * stage_to_demand

            # save scaled demand for each year by adding it to the results lists
            for year in group_years.index:
                partial_result = df_scaled[['result - value', 'stage - label', 'substage - label']].copy()
                partial_result['timeline - year'] = year
                results_list.append(partial_result)
                
                partial_messy = df_scaled.copy()
                partial_messy['timeline - year'] = year
                results_messy_list.append(partial_messy)
        
        self.results_original_format = pd.concat(results_list, ignore_index=True)
        self.results_original_format_full = pd.concat(results_messy_list, ignore_index=True)
        
        return self.results_original_format

    def pivot_result_single_alternative(self, index_label, column_label, value_label, use_full_df=False):
        """
        Returns a dataframe where the year is the index and the lifecycle (sub)stages are the columns.
        """
        df = self.results_original_format_full.copy() if use_full_df else self.results_original_format.copy()
        
        pivot_table = df.pivot_table(index=index_label, columns=column_label, values=value_label, aggfunc='sum')
        self.results_pivoted = pivot_table

        return pivot_table