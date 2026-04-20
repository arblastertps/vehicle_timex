
import bw2data as bd
import bw2calc as bc

import utils
import relink
import logging
import pandas as pd

from lci_parameters import *

class BBSettings:
    def __init__(self, background, foreground, db_df, impact_methods):
        logging.info("Started configuring settings.")
        # background settings
        self.model = background['model']
        self.pathway = background['pathway']
        self.background_year = background['year']

        self.get_database(db_df)
        self.set_database()

        # foreground settings 
        self.foreground_year = foreground['year']
        # component
        self.component = foreground['component']
        self.filler = foreground['filler']
        self.mf_filler = foreground['filler w%']
        self.mf_binding = foreground.get('coupling agent w%', 0)
        self.mf_matrix = 1 - self.mf_filler - self.mf_binding
        # multifunctionality
        self.mf_mode = foreground['mf mode']
        self.mf_param = foreground['mf param']
        self.set_mf_param(foreground)

        # impact methods assessed
        self.method_family = impact_methods['family']
        self.method_dict = impact_methods['methods dict']
        self.method_config = impact_methods['method config']

        logging.info("Finished configuring settings.")

    def get_database(self, db_df):
        model = self.model
        pathway = self.pathway
        year = self.background_year
        if model == pathway == 'ecoinvent':
            self.database = db_df.loc[db_df['type'] == 'background', 'name'].item()
        else:
            self.database = utils.select_premise_database(db_df, model, pathway, year)

    def set_database(self):
        foreground_db = bd.Database(automotive_foreground_name)
        background_db = bd.Database(self.database)
        relink.relink_pipeline(foreground_db, background_db)

    def set_mf_param(self, foreground):
        mf_mode = foreground['mf mode']
        mf_param = foreground['mf param']
        if mf_mode == 'CFF':
            self.cff_matrix_a = mf_param['matrix A']
            self.cff_matrix_qq = mf_param['matrix QQ']
            self.cff_compound_a = mf_param['compound A']
            self.cff_compound_qq = mf_param['compound QQ']
        if mf_mode == 'partitioning':
            self.partitioning_matrix_factor_of_good = mf_param.get('matrix allocation factor of good', 0)
            self.partitioning_compound_factor_of_good = mf_param.get('compound allocation factor of good', 0)
            self.partitioning_value_electricity = mf_param.get('incineration value of electricity', 0)
            self.partitioning_value_heat = mf_param.get('incineration value of heat', 0)
            self.partitioning_value_waste_matrix = mf_param.get('incineration value of waste matrix', 0)
            self.partitioning_value_waste_filler = mf_param.get('incineration value of waste filler', 0)
            self.partitioning_value_waste_binding = mf_param.get('incineration value of waste coupling agent', 0)

class BBFlows:
    def __init__(self, settings: BBSettings):
        logging.info(f"Started calculating flows.")
        self.settings = settings

        self.calculate_mass()
        self.calculate_r_shares()
        self.calculate_component_flows()
        logging.info(f"Finished calculating flows.")

    def calculate_mass(self):
        if self.settings.filler == 'talcum':
            mf_talcum = self.settings.mf_filler
            self.mass = calc_tpp_mass(mf_talcum) 
        if self.settings.filler == 'softwood':
            mf_softwood = self.settings.mf_filler
            mf_binding = self.settings.mf_binding
            self.mass = calc_spp_mass(mf_softwood, mf_binding)
        if self.settings.filler == 'hemp':
            mf_hemp = self.settings.mf_filler
            mf_binding = self.settings.mf_binding
            self.mass = calc_hpp_mass(mf_hemp, mf_binding)

    def calculate_r_shares(self):
        self._calculate_r_matrix_market(r_pp_market)

        if self.settings.filler == 'talcum':
            r_compound_input_dict = r_tpp_market
            r_compound_output_dict = r_tpp_eol
        if self.settings.filler == 'softwood':
            r_compound_input_dict = r_spp_market
            r_compound_output_dict = r_spp_eol
        if self.settings.filler == 'hemp':
            r_compound_input_dict = r_hpp_market
            r_compound_output_dict = r_hpp_eol
    
        self._calculate_r_compound_market(r_compound_input_dict)
        self._calculate_r_compound_eol(r_compound_output_dict)

    def _calculate_r_matrix_market(self, r_dict):
        """
        calculates secondary_matrix_share, which is what share (0-1) of the matrix used in creating new compound comes from recycled matrix
        """
        year = self.settings.foreground_year
        self.secondary_matrix_share = calc_r_share(year, r_pp_market)

    def _calculate_r_compound_market(self, r_dict):
        """
        calculates mf_recycled_compound, which is what share (0-1) of the compound used in manufacturing comes from recycled compound
        """
        year = self.settings.foreground_year
        self.mf_recycled_compound = calc_r_share(year, r_dict)

    def _calculate_r_compound_eol(self, r_dict):
        """
        calculates eol_recycling_share, which is what share (0-1) of the component is recycled at end-of-life
        """
        year = self.settings.foreground_year
        self.eol_recycling_share = calc_r_share(year, r_dict)

    def calculate_component_flows(self):
        # occurring before use
        self._calculate_matrix_to_part()
        self._calculate_filler_to_part()
        self._calculate_binding_to_part()
        self._calculate_r_compound_to_part()

        # occurring after use
        self._calculate_eol_flows()

        # concerning incineration
        if self.settings.filler == 'talcum':
            self.inc_matrix_electricity = incineration_pp_electricity # kWh per kg
            self.inc_matrix_heat = incineration_pp_heat # MJ per kg
            self.inc_filler_electricity = incineration_mineral_electricity # kWh per kg
            self.inc_filler_heat = incineration_mineral_heat # MJ per kg
        if self.settings.filler == 'softwood':
            self.inc_matrix_electricity = incineration_pp_electricity # kWh per kg
            self.inc_matrix_heat = incineration_pp_heat # MJ per kg
            self.inc_filler_electricity = incineration_softwood_electricity # kWh per kg
            self.inc_filler_heat = incineration_softwood_heat # MJ per kg
            self.inc_binding_electricity = incineration_binding_electricity # kWh per kg
            self.inc_binding_heat = incineration_binding_heat # MJ per kg
        if self.settings.filler == 'hemp':
            self.inc_matrix_electricity = incineration_pp_electricity # kWh per kg
            self.inc_matrix_heat = incineration_pp_heat # MJ per kg
            self.inc_filler_electricity = incineration_hemp_electricity # kWh per kg
            self.inc_filler_heat = incineration_hemp_heat # MJ per kg
            self.inc_binding_electricity = incineration_binding_electricity # kWh per kg
            self.inc_binding_heat = incineration_binding_heat # MJ per kg

        # concerning multifunctionality
        if self.settings.mf_mode == 'CFF':
            self._calculate_mf_flows_cff()
        if self.settings.mf_mode == 'partitioning':
            self._calculate_mf_flows_partitioning()

    def _calculate_losses_compound(self, final_value, loss_compounding, loss_injection_moulding):
        initial_value = final_value / (1 - loss_compounding) / (1 - loss_injection_moulding)
        losses = initial_value - final_value

        return initial_value, losses

    def _calculate_matrix_to_part(self):
        """
        calculates mass flows (kg/component) of matrix material (both primary & recycled) from compounding to manufacturing
        """
        matrix_in_part = self.settings.mf_matrix * self.mass * (1 - self.mf_recycled_compound)
        matrix_input, matrix_loss = self._calculate_losses_compound(matrix_in_part, loss_compounding, loss_injection_moulding)
        self.matrx_input = matrix_input
        self.matrix_loss = matrix_loss

        self.matrix_input_primary = matrix_input * (1 - self.secondary_matrix_share)
        self.matrix_input_secondary = matrix_input * self.secondary_matrix_share

    def _calculate_filler_to_part(self):
        """
        calculates mass flows (kg/component) of filler material from compounding to manufacturing
        """
        filler_in_part = self.settings.mf_filler * self.mass * ( 1 - self.mf_recycled_compound)
        filler_input, filler_loss = self._calculate_losses_compound(filler_in_part, loss_compounding, loss_injection_moulding)
        self.filler_input = filler_input
        self.filler_loss = filler_loss        

    def _calculate_binding_to_part(self):
        """
        calculates mass flows (kg/component) of coupling agent from compounding to manufacturing
        """
        if self.settings.mf_binding == 0: return

        binding_in_part = self.settings.mf_binding * self.mass * ( 1 - self.mf_recycled_compound)
        binding_input, binding_loss = self._calculate_losses_compound(binding_in_part, loss_compounding, loss_injection_moulding)
        self.binding_input = binding_input
        self.binding_loss = binding_loss

    def _calculate_r_compound_to_part(self):
        """
        calculates mass flows (kg/component) of secondary compound from compounding to manufacturing
        """
        r_compound_in_part = self.mass * self.mf_recycled_compound
        r_compound_input, r_compound_loss = self._calculate_losses_compound(r_compound_in_part, loss_compounding, loss_injection_moulding)
        self.r_compound_input = r_compound_input
        self.r_compound_loss = r_compound_loss
        
    def _calculate_eol_flows(self):
        """
        calculates mass flow (kg/component) of materials & compound following use
        """
        mass_incinerated = self.mass * (1 - self.eol_recycling_share)
        self.matrix_incinerated = mass_incinerated * self.settings.mf_matrix
        self.filler_incinerated = mass_incinerated * self.settings.mf_filler
        if self.settings.mf_binding > 0: self.binding_incinerated = mass_incinerated * self.settings.mf_binding

        self.r_compound_output = self.mass * self.eol_recycling_share

    def _calculate_mf_flows_cff(self):
        # use of secondary material
        scaled_matrix_input_secondary, scaled_matrix_input_substitution = self._calculate_cff_flows_recycling(
            self.matrix_input_secondary, 'good', self.settings.cff_matrix_a, self.settings.cff_matrix_qq
        )
        self.scaled_matrix_input_secondary = scaled_matrix_input_secondary
        self.scaled_matrix_input_substitution = scaled_matrix_input_substitution

        scaled_r_compound_input, scaled_r_compound_input_substitution = self._calculate_cff_flows_recycling(
            self.r_compound_input, 'good', self.settings.cff_compound_a, self.settings.cff_compound_qq
        )
        self.scaled_r_compound_input = scaled_r_compound_input
        self.scaled_r_compound_input_substitution = scaled_r_compound_input_substitution

        self.scaled_r_compound_input_substitution_matrix = scaled_r_compound_input_substitution * self.settings.mf_matrix
        self.scaled_r_compound_input_substitution_filler = scaled_r_compound_input_substitution * self.settings.mf_filler
        if self.settings.mf_binding > 0:
            self.scaled_r_compound_input_substitution_binding = scaled_r_compound_input_substitution * self.settings.mf_binding

        # incineration of waste (manufacturing)
        self.total_matrix_loss = self.matrix_loss + self.r_compound_loss * self.settings.mf_matrix
        self.total_filler_loss = self.filler_loss + self.r_compound_loss * self.settings.mf_filler

        scaled_matrix_loss, electricity_incineration_matrix_loss, heat_incineration_matrix_loss = self._calculate_cff_flows_incineration(
            self.total_matrix_loss, self.inc_matrix_electricity, self.inc_matrix_heat
        )
        scaled_filler_loss, electricity_incineration_filler_loss, heat_incineration_filler_loss = self._calculate_cff_flows_incineration(
            self.total_filler_loss, self.inc_filler_electricity, self.inc_filler_heat
        )

        self.scaled_matrix_incineration_manufacturing = scaled_matrix_loss
        self.scaled_filler_incineration_manufacturing = scaled_filler_loss
        
        electricity_incineration_manufacturing = electricity_incineration_matrix_loss + electricity_incineration_filler_loss
        heat_incineration_manufacturing = heat_incineration_matrix_loss + heat_incineration_filler_loss

        if self.settings.mf_binding > 0:
            total_binding_loss = self.binding_loss + self.r_compound_loss * self.settings.mf_binding
            scaled_binding_loss, electricity_incineration_binding_loss, heat_incineration_binding_loss = self._calculate_cff_flows_incineration(
                total_binding_loss, self.inc_binding_electricity, self.inc_binding_heat
            )
            self.scaled_binding_incineration_manufacturing = scaled_binding_loss
            electricity_incineration_manufacturing += electricity_incineration_binding_loss
            heat_incineration_manufacturing += heat_incineration_binding_loss

        self.electricity_incineration_manufacturing = electricity_incineration_manufacturing
        self.heat_incineration_manufacturing = heat_incineration_manufacturing

        # recycling of waste (end-of-life)
        scaled_r_compound_eol, scaled_r_compound_eol_substitution = self._calculate_cff_flows_recycling(
            self.r_compound_output, 'waste', self.settings.cff_compound_a, self.settings.cff_compound_qq
        )
        self.scaled_r_compound_eol = scaled_r_compound_eol
        self.scaled_r_compound_eol_substitution = scaled_r_compound_eol_substitution

        self.scaled_r_compound_eol_substitution_matrix = scaled_r_compound_eol_substitution * self.settings.mf_matrix
        self.scaled_r_compound_eol_substitution_filler = scaled_r_compound_eol_substitution * self.settings.mf_filler
        if self.settings.mf_binding > 0:
            self.scaled_r_compound_eol_substitution_binding = scaled_r_compound_eol_substitution * self.settings.mf_binding

        # incineration of waste (end-of-life)
        scaled_matrix_incinerated, electricity_incineration_matrix_eol, heat_incineration_matrix_eol = self._calculate_cff_flows_incineration(
            self.matrix_incinerated, self.inc_matrix_electricity, self.inc_matrix_heat
        )
        scaled_filler_incinerated, electricity_incineration_filler_eol, heat_incineration_filler_eol = self._calculate_cff_flows_incineration(
            self.filler_incinerated, self.inc_filler_electricity, self.inc_filler_heat
        )

        self.scaled_matrix_incineration_eol = scaled_matrix_incinerated
        self.scaled_filler_incineration_eol = scaled_filler_incinerated

        electricity_incineration_eol = electricity_incineration_matrix_eol + electricity_incineration_filler_eol
        heat_incineration_eol = heat_incineration_matrix_eol + heat_incineration_filler_eol

        if self.settings.mf_binding > 0:
            scaled_binding_incinerated, electricity_binding_matrix_eol, heat_binding_matrix_eol = self._calculate_cff_flows_incineration(
            self.binding_incinerated, self.inc_binding_electricity, self.inc_binding_heat
        )
            self.scaled_binding_incineration_eol = scaled_binding_incinerated
            electricity_incineration_eol += electricity_binding_matrix_eol
            heat_incineration_eol += heat_binding_matrix_eol

        self.electricity_incineration_eol = electricity_incineration_eol
        self.heat_incineration_eol = heat_incineration_eol

    def _calculate_mf_flows_partitioning(self):
        # use of secondary material
        self.scaled_matrix_input_secondary = self._calculate_partitioned_flows(
            self.matrix_input_secondary, self.settings.partitioning_matrix_factor_of_good
        )
        self.scaled_r_compound_input = self._calculate_partitioned_flows(
            self.r_compound_input, self.settings.partitioning_compound_factor_of_good
        )

        # incineration of waste (manufacturing)
        self.total_matrix_loss = self.matrix_loss + self.r_compound_loss * self.settings.mf_matrix
        self.total_filler_loss = self.filler_loss + self.r_compound_loss * self.settings.mf_filler

        self.scaled_matrix_incineration_manufacturing = self._calculate_partitioned_flows_incineration(
            self.total_matrix_loss, self.settings.partitioning_value_waste_matrix, self.inc_matrix_electricity, self.inc_matrix_heat
        )
        self.scaled_filler_incineration_manufacturing = self._calculate_partitioned_flows_incineration(
            self.total_filler_loss, self.settings.partitioning_value_waste_filler, self.inc_filler_electricity, self.inc_filler_heat
        )

        if self.settings.mf_binding > 0:
            total_binding_loss = self.binding_loss + self.r_compound_loss * self.settings.mf_binding
            self.scaled_binding_incineration_manufacturing = self._calculate_partitioned_flows_incineration(
                total_binding_loss, self.settings.partitioning_value_waste_binding, self.inc_binding_electricity, self.inc_binding_heat
            )

        # recycling of waste (end-of-life)
        self.scaled_r_compound_eol = self._calculate_partitioned_flows(
            self.r_compound_output, (1 - self.settings.partitioning_compound_factor_of_good)
        )

        # incineration of waste (end-of-life)
        self.scaled_matrix_incineration_eol = self._calculate_partitioned_flows_incineration(
            self.matrix_incinerated, self.settings.partitioning_value_waste_matrix, self.inc_matrix_electricity, self.inc_matrix_heat
        )
        self.scaled_filler_incineration_eol = self._calculate_partitioned_flows_incineration(
            self.filler_incinerated, self.settings.partitioning_value_waste_filler, self.inc_filler_electricity, self.inc_filler_heat
        )

        if self.settings.mf_binding > 0:
            self.scaled_binding_incineration_eol = self._calculate_partitioned_flows_incineration(
                self.binding_incinerated, self.settings.partitioning_value_waste_binding, self.inc_binding_electricity, self.inc_binding_heat
            )

    def _calculate_cff_flows_recycling(self, quantity, function_used, a_factor, qq_factor):
        """
        calculates (adjusted/additional) flows emerging from applying the Circular Footprint Formula (CFF) to the use and creation of recycled material
        """
        if function_used == 'good':
            scaled_waste_flow = quantity * a_factor
            scaled_substituted_flow = quantity * (1 - a_factor) * qq_factor

        if function_used == 'waste':
            scaled_waste_flow = quantity * (1 - a_factor)
            scaled_substituted_flow = -1 * quantity * (1 - a_factor) * qq_factor

        return scaled_waste_flow, scaled_substituted_flow

    def _calculate_cff_flows_incineration(self, quantity, electricity_generation, heat_generation):
        """
        calculates (adjusted/additional) flows emerging from applying the Circular Footprint Formula (CFF) to energy recovered from incineration

        in contrast to _calculate_cff_flows_recycling, this function is only used for wastes generated (never energy used) and does not require A or QQ factors
        """
        scaled_waste_flow = quantity
        scaled_electricity_flow = -1 * quantity * electricity_generation
        scaled_heat_flow = -1 * quantity * heat_generation

        return scaled_waste_flow, scaled_electricity_flow, scaled_heat_flow

    def _calculate_partitioned_flows(self, quantity, allocation_factor):
        """
        calculates (adjusted) flows emerging from applying partitioning to the use and creation of recycled material
        """
        scaled_flow = quantity * allocation_factor

        return scaled_flow
    
    def _calculate_partitioned_flows_incineration(self, quantity, value, electricity_generation, heat_generation):
        """
        calculates (adjusted) flows emerging from applying partitioning to energy recovered from incineration
        """   
        value_quantity = quantity * value # [kg] * [VALUE/kg] --> [VALUE]
        value_electricity = quantity * electricity_generation * self.settings.partitioning_value_electricity # [kg] * [kWh/kg] * [VALUE/kWh] --> [VALUE]
        value_heat = quantity * heat_generation * self.settings.partitioning_value_heat # [kg] * [MJ/kg] * [VALUE/MJ] --> [VALUE]

        total_value = abs(value_quantity) + abs(value_electricity) + abs(value_heat)
        allocation_factor_quantity = abs(value_quantity / total_value)

        scaled_flow = quantity * allocation_factor_quantity

        return scaled_flow
    
class BBImpacts:
    def __init__(self, flows: BBFlows):
        logging.info(f"Started calculating impacts.")
        self.settings = flows.settings
        self.flows = flows

        self.assign_functions_to_flows()
        self.determine_functional_units()
        self.calculate_impacts()
        logging.info("Finished calculating impacts.")
        logging.info("Preparing impacts for export.")
        self.export_impacts()
        logging.info("Impacts ready for export.")

    def assign_functions_to_flows(self):
        # assign processes used for all materials
        self.process_matrix_primary = bd.get_node(name=aua_pp_primary, database=automotive_foreground_name)
        self.process_matrix_secondary = bd.get_node(name=aua_pp_secondary, database=automotive_foreground_name)
        self.process_inc_matrix = bd.get_node(name=aua_pp_incineration, database=automotive_foreground_name)
        self.process_use_energy = bd.get_node(name=aua_use_energy, database=automotive_foreground_name)
        self.process_electricity = bd.get_node(name=aua_electricity, database=automotive_foreground_name)
        self.process_heat = bd.get_node(name=aua_heat, database=automotive_foreground_name)
        # assign material-specific processes
        if self.settings.filler == 'talcum':
            self.process_filler = bd.get_node(name=aua_talcum, database=automotive_foreground_name)
            self.process_compounding = bd.get_node(name=aua_tpp_compounding, database=automotive_foreground_name)
            self.process_drying = bd.get_node(name=aua_tpp_drying, database=automotive_foreground_name)
            self.process_injection = bd.get_node(name=aua_tpp_injection, database=automotive_foreground_name)
            self.process_inc_filler = bd.get_node(name=aua_talcum_incineration, database=automotive_foreground_name)
            self.process_compound_recycling = bd.get_node(name=aua_tpp_mech_recycling, database=automotive_foreground_name)
        if self.settings.filler == 'softwood':
            self.process_filler = bd.get_node(name=aua_softwood, database=automotive_foreground_name)
            self.process_binding = bd.get_node(name=aua_binding, database=automotive_foreground_name)
            self.process_compounding = bd.get_node(name=aua_spp_compounding, database=automotive_foreground_name)
            self.process_drying = bd.get_node(name=aua_spp_drying, database=automotive_foreground_name)
            self.process_injection = bd.get_node(name=aua_spp_injection, database=automotive_foreground_name)
            self.process_inc_filler = bd.get_node(name=aua_softwood_incineration, database=automotive_foreground_name)
            self.process_inc_binding = bd.get_node(name=aua_binding_incineration, database=automotive_foreground_name)
            self.process_compound_recycling = bd.get_node(name=aua_spp_mech_recycling, database=automotive_foreground_name)
        if self.settings.filler == 'hemp':
            self.process_filler = bd.get_node(name=aua_hemp, database=automotive_foreground_name)
            self.process_binding = bd.get_node(name=aua_binding, database=automotive_foreground_name)
            self.process_compounding = bd.get_node(name=aua_hpp_compounding, database=automotive_foreground_name)
            self.process_drying = bd.get_node(name=aua_hpp_drying, database=automotive_foreground_name)
            self.process_injection = bd.get_node(name=aua_hpp_injection, database=automotive_foreground_name)
            self.process_inc_filler = bd.get_node(name=aua_hemp_incineration, database=automotive_foreground_name)
            self.process_inc_binding = bd.get_node(name=aua_binding_incineration, database=automotive_foreground_name)
            self.process_compound_recycling = bd.get_node(name=aua_hpp_mech_recycling, database=automotive_foreground_name)

    def determine_functional_units(self):
        # store functional units in MultiLCA format
        self.functional_units = {}

        # add functional units for matrix building blocks
        # before use
        label = 'input of primary matrix'
        self.add_to_functional_units(label, self.process_matrix_primary, self.flows.matrix_input_primary)
        label = 'input of recycled matrix'
        self.add_to_functional_units(label, self.process_matrix_secondary, self.flows.scaled_matrix_input_secondary)
        label = 'incineration of matrix, prior to use'
        self.add_to_functional_units(label, self.process_inc_matrix, self.flows.scaled_matrix_incineration_manufacturing)
        # after use
        label = 'incineration of matrix, end-of-life'
        self.add_to_functional_units(label, self.process_inc_matrix, self.flows.scaled_matrix_incineration_eol)

        # add functional units for filler building blocks
        # before use
        label = 'input of primary filler'
        self.add_to_functional_units(label, self.process_filler, self.flows.filler_input)
        label = 'incineration of filler, prior to use'
        self.add_to_functional_units(label, self.process_inc_filler, self.flows.scaled_filler_incineration_manufacturing)
        # after use
        label = 'incineration of filler, end-of-life'
        self.add_to_functional_units(label, self.process_inc_filler, self.flows.scaled_filler_incineration_eol)

        # add functional units for compound building blocks
        # before use
        label = 'input of recycled compound'
        self.add_to_functional_units(label, self.process_compound_recycling, self.flows.scaled_r_compound_input)
        # after use 
        label = 'recycling of compound, end-of-life'
        self.add_to_functional_units(label, self.process_compound_recycling, self.flows.scaled_r_compound_eol)

        # add additional functional units for coupling agent, but only if the compound has it
        try:
            # before use
            label = 'input of primary coupling agent'
            self.add_to_functional_units(label, self.process_binding, self.flows.binding_input)
            label = 'incineration of coupling agent, prior to use'
            self.add_to_functional_units(label, self.process_inc_binding, self.flows.scaled_binding_incineration_manufacturing)
            # after use
            label = 'incineration of coupling agent, end-of-life'
            self.add_to_functional_units(label, self.process_inc_binding, self.flows.scaled_binding_incineration_eol)           
        except AttributeError:
            pass

        # add additional functional units additional burdens and credits from CFF, if this is how multifunctionality is resolved
        try:
            # material recycling
            label = 'CFF burdens for use of recycled material, matrix'
            self.add_to_functional_units(label, self.process_matrix_primary, self.flows.scaled_matrix_input_substitution)

            label = 'CFF burdens for use of recycled material, matrix (in compound)'
            self.add_to_functional_units(label, self.process_matrix_primary, self.flows.scaled_r_compound_input_substitution_matrix)
            label = 'CFF burdens for use of recycled material, filler (in compound)'
            self.add_to_functional_units(label, self.process_filler, self.flows.scaled_r_compound_input_substitution_filler)

            label = 'CFF credits for provision of recycled material, matrix (in compound)'
            self.add_to_functional_units(label, self.process_matrix_primary, self.flows.scaled_r_compound_eol_substitution_matrix)
            label = 'CFF credits for provision of recycled material, filler (in compound)'
            self.add_to_functional_units(label, self.process_filler, self.flows.scaled_r_compound_eol_substitution_filler)

            try:
                label = 'CFF burdens for use of recycled material, coupling agent (in compound)'
                self.add_to_functional_units(label, self.process_binding, self.flows.scaled_r_compound_input_substitution_binding)
                label = 'CFF credits for provision of recycled material, coupling agent (in compound)'
                self.add_to_functional_units(label, self.process_binding, self.flows.scaled_r_compound_eol_substitution_binding)
            except AttributeError:
                pass

            # energy recovery
            label = 'CFF credit for energy recovery, electricity, prior to use'
            self.add_to_functional_units(label, self.process_electricity, self.flows.electricity_incineration_manufacturing)
            label = 'CFF credit for energy recovery, heat, prior to use'
            self.add_to_functional_units(label, self.process_heat, self.flows.heat_incineration_manufacturing)
            label = 'CFF credit for energy recovery, electricity, end-of-life'
            self.add_to_functional_units(label, self.process_electricity, self.flows.electricity_incineration_eol)
            label = 'CFF credit for energy recovery, heat, end-of-life'
            self.add_to_functional_units(label, self.process_heat, self.flows.heat_incineration_eol)
        except AttributeError:
            pass

        # add additional functional units
        label = 'compounding of new compound'
        mass_primary_before_compounding, _ = self.flows._calculate_losses_compound(self.flows.mass * (1 - self.flows.mf_recycled_compound), loss_compounding, loss_injection_moulding)
        self.add_to_functional_units(label, self.process_compounding, mass_primary_before_compounding)
        label = 'drying of compound'
        mass_before_injection_moulding, _ = self.flows._calculate_losses_compound(self.flows.mass, 0, loss_injection_moulding)
        self.add_to_functional_units(label, self.process_drying, mass_before_injection_moulding) # process is relative to 1 kg of dried compound
        label = 'injection moulding of component'
        self.add_to_functional_units(label, self.process_injection, self.flows.mass) # process is relative to 1 kg of manufactured component
        label = 'mass-induced energy use, 1 t-km'
        self.add_to_functional_units(label, self.process_use_energy, 1)

    def add_to_functional_units(self, label, node, value):
        self.functional_units[f"{label}; {node['name']}; {value}"] = {node.id: value}

    def calculate_impacts(self):
        # create data object for MultiLCA calculations
        data_objs = bd.get_multilca_data_objs(self.functional_units, self.settings.method_config)
        # give functional units and perform calculations
        lca = bc.MultiLCA(
            demands=self.functional_units,
            method_config=self.settings.method_config,
            data_objs=data_objs,
        )
        lca.lci()
        lca.lcia()
        # store results
        self.results = lca.scores

        return

    def export_impacts(self):
        """
        Extract impact category results from dictionaries and format in a DataFrame.

        Format of initial dictionary: {(method:tuple, label:str): lcia.score}
        """ 
        # create a list to hold rows of data
        data = []

        # retrieve data that holds for all functional units & impact categories
        impact_family = self.settings.method_family
        background_model = self.settings.model
        background_pathway = self.settings.pathway
        background_year = self.settings.background_year
        component_label = self.settings.component
        component_filler_mf = self.settings.mf_filler
        component_mass = self.flows.mass
        analysis_mf_mode = self.settings.mf_mode
        analysis_mf_parameters = self.settings.mf_param
        scenario_year = self.settings.foreground_year
        scenario_r_matrix_share = self.flows.secondary_matrix_share
        scenario_r_compound_share = self.flows.mf_recycled_compound
        scenario_r_eol_share = self.flows.eol_recycling_share

        # extract data from the nested dictionary
        for method_label, score in self.results.items():
            # retrieve relevant information
            impact_category = method_label[0][2]
            impact_unit = self.settings.method_dict[impact_category]

            label_tuple = tuple(x for x in method_label[1].split('; '))
            label = label_tuple[0]
            fu_process = label_tuple[1]
            fu_value = float(label_tuple[2])

            # add data to the list
            data.append({
                # information of functional unit
                'building block - label': label,
                'building block - fu process': fu_process,
                'building block - fu value': fu_value,
                # information on impact category & result
                'result - impact family': impact_family,
                'result - impact category': impact_category,
                'result - unit': impact_unit,
                'result - value': score,
                # information on component
                'component - label': component_label,
                'component - filler w%': component_filler_mf,
                'component - mass': component_mass,
                # information on background scenario
                'background - model': background_model,
                'background - pathway': background_pathway,
                'background - year': background_year,
                # information on foreground scenario
                'scenario - year': scenario_year,
                'scenario - recycled matrix share': scenario_r_matrix_share,
                'scenario - recycled compound share': scenario_r_compound_share,
                'scenario - end-of-life recycling share': scenario_r_eol_share,
                # information on analysis
                'analysis - mf mode': analysis_mf_mode,
                'analysis - mf parameters': analysis_mf_parameters,
            })

        # convert to a dataframe
        self.bb_for_export_as_list = data
        self.bb_for_export_as_df = pd.DataFrame(data)

        return