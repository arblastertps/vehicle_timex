import numpy as np
from bisect import bisect_right
from scipy.stats import weibull_min
from scipy.special import gamma

"""
automotive case

alternatives:
- tpp: talcum-polypropylene compound
- spp: softwood-polypropylene compound
- hpp: hemp-polypropylene compound

sub-questions of analysis
- optimise composition: this is a degree of freedom for the novel compounds
- consider end-of-life uncertainty: this is subject to future socio-technical developments
"""
### values

# volume of component (m3)
v_tpp = 428/1e6
v_spp = 428/1e6
v_hpp = 428/1e6

# composition of talcum-PP compound (mass fractions)
def calc_tpp_matrix(filler):
    return 1 - filler

tpp_filler_default = 0.13
tpp_matrix_default = calc_tpp_matrix(tpp_filler_default)

# composition of softwood-PP compound (mass fractions)
def calc_spp_matrix(filler, binding):
    return 1 - filler - binding

spp_filler_default = 0.14
spp_filler_min = 0.10
spp_filler_max = 0.20
spp_filler_step = 0.02
spp_binding_default = 0.03
spp_matrix_default = calc_spp_matrix(spp_filler_default, spp_binding_default)

# composition of hemp-PP compound (mass fractions)
def calc_hpp_matrix(filler, binding):
    return 1 - filler - binding

hpp_filler_default = 0.15
hpp_filler_min = 0.10
hpp_filler_max = 0.20
hpp_filler_step = 0.02
hpp_binding_default = 0.03
hpp_matrix_default = calc_hpp_matrix(hpp_filler_default, hpp_binding_default)

# densities (kg/m3)
rho_pp = 900
rho_talcum = 2730
rho_binding = 900
rho_softwood = 1430
rho_hemp = 1460

# mass of talcum-PP trim
def calc_tpp_mass(mf_talcum):
    mf_pp = calc_tpp_matrix(mf_talcum)

    # calculate volume fractions [-]
    inverse = mf_pp/rho_pp + mf_talcum/rho_talcum
    vf_pp = (mf_pp / rho_pp) / inverse
    vf_talcum = (mf_talcum / rho_talcum) / inverse

    # calculate mass [kg]
    mass = v_tpp * (vf_pp * rho_pp + vf_talcum * rho_talcum)

    return mass

# mass of softwood-PP trim
def calc_spp_mass(mf_softwood, mf_binding):
    mf_pp = calc_spp_matrix(mf_softwood, mf_binding)

    # calculate volume fractions [-]
    inverse = mf_pp/rho_pp + mf_binding/rho_binding + mf_softwood/rho_softwood
    vf_pp = (mf_pp / rho_pp) / inverse
    vf_binding = (mf_binding / rho_binding) / inverse
    vf_softwood = (mf_softwood / rho_softwood) / inverse

    # calculate mass [kg]
    mass = v_tpp * (vf_pp * rho_pp + vf_binding * rho_binding + vf_softwood * rho_softwood)

    return mass

# mass of hemp-PP trim
def calc_hpp_mass(mf_hemp, mf_binding):
    mf_pp = calc_hpp_matrix(mf_hemp, mf_binding)

    # calculate volume fractions [-]
    inverse = mf_pp/rho_pp + mf_binding/rho_binding + mf_hemp/rho_hemp
    vf_pp = (mf_pp / rho_pp) / inverse
    vf_binding = (mf_binding / rho_binding) / inverse
    vf_hemp = (mf_hemp / rho_hemp) / inverse

    # calculate mass [kg]
    mass = v_tpp * (vf_pp * rho_pp + vf_binding * rho_binding + vf_hemp * rho_hemp)

    return mass

# calculate default masses
m_tpp = calc_tpp_mass(tpp_filler_default)
m_spp = calc_spp_mass(spp_filler_default, spp_binding_default)
m_hpp = calc_hpp_mass(hpp_filler_default, hpp_binding_default)

# manufacturing waste
loss_compounding = 0.03
loss_injection_moulding = 0.04

### temporal & lifetime characteristics
# parameters for Weibull distribution of lifetime
trim_lifetime = 18.1 # mean lifetime in years
trim_lifetime_shape = 3.5 # shape parameter
trim_lifetime_scale = trim_lifetime / gamma(1 + 1/trim_lifetime_shape) # calculate Weibull scale parameter from mean and shape

trim_yearly_use = 15000 # km per year per component
trim_lifetime_use = trim_yearly_use * trim_lifetime # mean lifetime use

introduction_year = 2030
scaleup_time = 4 # years
plateau_time = 36 # years
decay_time = 35 # years

dynamic_first_year = 2030
dynamic_final_year = dynamic_first_year + scaleup_time + plateau_time + decay_time

imminent_year = 2030
advanced_year = 2070

# stock and flow functions
def inflow_in_year(year):
    """Compute the inflow for a given year. Inflow plateaus at a value of 1."""
    inflow = 0

    if introduction_year <= year <= dynamic_final_year - decay_time:
        inflow = 1
        if year < introduction_year + scaleup_time:
            inflow = inflow * (year - introduction_year + 1) / (scaleup_time + 1)

    return inflow

def weibull_survival(ages):
    """Calculate survival probability for given ages."""
    return weibull_min.sf(ages, c=trim_lifetime_shape, scale=trim_lifetime_scale)

def stock_in_year(year):
    """
    Calculate stock in a given year.
    
    Stock is the sum of all surviving cohorts from previous years.
    """
    if year < introduction_year: return 0
    if year > dynamic_final_year: return 0

    # Calculate ages for all cohorts from first year to current year
    ages = np.arange(0, year - introduction_year + 1)
    cohort_years = year - ages
    
    # Get inflows for all cohort years
    cohort_inflows = np.array([inflow_in_year(y) for y in cohort_years])
    
    # To get the stock of a year, we add 0.5 to the ages to represent mid-year survival
    survival_probs = weibull_survival(ages + 0.5)
    
    # Sum all contributions
    stock = np.sum(cohort_inflows * survival_probs)
    
    return stock

def outflow_in_year(year):
    """
    Calculate outflow in a given year.
    
    Outflow = Stock[year-1] + Inflow[year] - Stock[year]
    """
    if year < introduction_year: return 0
    if year > dynamic_final_year: return 0
    
    stock_previous = stock_in_year(year - 1)
    inflow_current = inflow_in_year(year)
    stock_current = stock_in_year(year)
    
    outflow = stock_previous + inflow_current - stock_current
    
    return max(0, outflow)  # Ensure non-negative

def demand_use_in_year(stock, mass_difference):
    """
    Compute the use of (the relevant portion of) the stock for a given year.

    Use = share of stock * yearly use intensity * mass difference
    Unit: ton-km per year for number of components
    """
    use = stock * trim_yearly_use * mass_difference
    use = use / 1000 # convert from kg-km to tonne-km

    return use

# create a lookup DataFrame for inflow, outflow, stocks, and use per year


# parallel functions to some of the above in case of a mosaic time-explicit approach
def mosaic_inflow(year, mosaic_start):
    """mosaic_start is defined as the year in which the inflow occurs, so this function returns zero every year except for that one."""
    inflow = 1 if year == mosaic_start else 0

    return inflow 

def mosaic_stock(year, mosaic_start):
    if year < mosaic_start: return 0
    if year > dynamic_final_year: return 0

    # Calculate age of cohort (at mid-year)
    age = year - mosaic_start + 0.5

    # Instead of the survival curve, we use the mean lifetime
    if age < trim_lifetime: return 1

    # To deal with a trim_lifetime that isn't a clean integer, set residual stock in final year
    if age > trim_lifetime + 1: 
        return 0
    else:
        return trim_lifetime + 0.5 - age
    
def mosaic_outflow(year, mosaic_start):
    if year < mosaic_start: return 0
    if year > dynamic_final_year: return 0

    # Calculate age of cohort (at mid-year)
    age = year - mosaic_start + 0.5

    # Instead of the survival curve, we use the mean lifetime
    if trim_lifetime + 1 > age > trim_lifetime: 
        return 1
    else:
        return 0 

# parallel functions for a semi-metabolic approach (not actively used at present)
def semi_metabolic_stock(year, mosaic_start):
    """Compute remaining stock (out of 1) in a given year, relative to mosaic_start, which is the year at which the initial inflow occurred."""
    if year < mosaic_start: return 0
    if year > dynamic_final_year: return 0

    # Calculate age of cohort (at mid-year)
    age = year - mosaic_start + 0.5

    # As we're only dealing with one cohort, the stock is exactly equal to what has survived
    stock = weibull_survival(age)
    
    return stock

def semi_metabolic_outflow(year, mosaic_start):
    """
    Calculate outflow in a given year.
    
    Outflow = Stock[year-1] + Inflow[year] - Stock[year]
    """
    if year < mosaic_start: return 0
    if year > dynamic_final_year: return 0

    stock_previous = semi_metabolic_stock(year - 1, mosaic_start)
    inflow_current = mosaic_inflow(year, mosaic_start)
    stock_current = semi_metabolic_stock(year, mosaic_start)
    
    outflow = stock_previous + inflow_current - stock_current
    
    return max(0, outflow)  # Ensure non-negative

### circularity characteristics
# recycling share function, using linear interpolation 
def calc_r_share(year, r_dict):
    # Direct lookup - fastest path
    if year in r_dict:
        return r_dict[year]
    
    years = sorted(r_dict.keys())
    
    # if up to first year
    if year <= years[0]:
        return r_dict[years[0]]
    
    # if final year and beyond
    if year >= years[-1]:
        return r_dict[years[-1]]
    
    # Binary search to find the right interval
    idx = bisect_right(years, year)
    y0, y1 = years[idx - 1], years[idx]
    v0, v1 = r_dict[y0], r_dict[y1]
    
    slope = (v1 - v0) / (y1 - y0)
    return v0 + slope * (year - y0)

# recycling of PP: share of recycled PP in PP being used in the creation of new compound material
r_pp_market = {2025:0.0, 2030: 0.3}

# recycling of compounds: if 1 kg were available for recycling, what's the best-case-scenario recycled material created?
tpp_recycling_factor = 0.8
spp_recycling_factor = 0.8
hpp_recycling_factor = 0.8

# recycling of compounds: share of waste compound recycled instead of incinerated
r_tpp_eol = {2030: 0.0, 2050: tpp_recycling_factor}
r_spp_eol = {2030: 0.0, 2050: spp_recycling_factor}
r_hpp_eol = {2030: 0.0, 2050: hpp_recycling_factor}

# recycling of compounds: share of demand for compound satisfied by secondary compound (from mechanical recycling)
r_tpp_market = {2030: 0.0, 2050: tpp_recycling_factor * (1-loss_injection_moulding)}
# pre-compute r_share values for all years we need
years_range = range(dynamic_first_year, dynamic_final_year - decay_time)
r_spp_eol_lookup = {y: calc_r_share(y, r_spp_eol) for y in years_range}
r_hpp_eol_lookup = {y: calc_r_share(y, r_hpp_eol) for y in years_range}
# now calculate the market shares: r_share values (kg recycled material per kg output) is multiplied by previous outflow (obtaining available r_compound), multiplied by (1-loss) / inflow (obtaining share of required compound input; equivalent to dividing by (inflow/(1-loss)))
r_spp_market = {
    y: r_spp_eol_lookup[y] * outflow_in_year(y-1) * (1-loss_injection_moulding) / inflow_in_year(y)
    for y in years_range
}
r_spp_market[dynamic_first_year - 1] = 0.0

r_hpp_market = {
    y: r_hpp_eol_lookup[y] * outflow_in_year(y-1) * (1-loss_injection_moulding) / inflow_in_year(y)
    for y in years_range
}
r_hpp_market[dynamic_first_year - 1] = 0.0

# values for energy recovered from incineration, from Haupt et al. (2018)
incineration_pp_electricity = 1.45 # kWh per kg, based on mixed plastics
incineration_pp_heat = 8.31 # MJ per kg, based on mixed plastics
incineration_mineral_electricity = 0 # kWh per kg
incineration_mineral_heat = 0 # MJ per kg
incineration_binding_electricity = 1.45 # kWh per kg, based on mixed plastics
incineration_binding_heat = 8.31 # MJ per kg, based on mixed plastics
incineration_softwood_electricity = 0.75 # kWh per kg, based on cardboard
incineration_softwood_heat = 4.3 # MJ per kg, based on cardboard
incineration_hemp_electricity = 0.75 # kWh per kg, based on cardboard
incineration_hemp_heat = 4.3 # MJ per kg, based on cardboard

# values for applying circular footprint formulate (CFF)
cff_pp_a = 0.5
cff_tpp_a = 0.5
cff_spp_a = 0.5
cff_hpp_a = 0.5

cff_a_min = 0.2
cff_a_max = 0.8
cff_a_step = 0.05

cff_pp_qq = 0.9
cff_tpp_qq = 0.9
cff_spp_qq = 0.9
cff_hpp_qq = 0.9

# structure parameters for multifunctionality s(assumed to be constact across alternatives)
economic_allocation_param = {
    'matrix allocation factor of good': 1, # 0-1 share; assume waste collected for recycling has near-zero value
    'compound allocation factor of good': 1, # 0-1 share; assume waste collected for recycling has near-zero value
    'incineration value of electricity': 0.08, # EUR per kWh
    'incineration value of heat': 0.02, # EUR per MJ
    'incineration value of waste matrix': -0.15, # EUR per kg; assume waste collected for incineration has small negative value
    'incineration value of waste filler': -0.15, # EUR per kg; assume waste collected for incineration has small negative value
    'incineration value of waste coupling agent': -0.15, # EUR per kg; assume waste collected for incineration has small negative value
}

cutoff_allocation_param = {
    'matrix allocation factor of good': 1, # 0-1 share
    'compound allocation factor of good': 1, # 0-1 share
    'incineration value of electricity': 0, # value per kWh; dummy value
    'incineration value of heat': 0, # value per MJ; dummy value
    'incineration value of waste matrix': 1, # value per kg
    'incineration value of waste filler': 1, # value per kg
    'incineration value of waste coupling agent': 1, # value per kg 
}

CFF_param = {
    'matrix A': 0.5,
    'matrix QQ': 0.9,
    'compound A': 0.5,
    'compound QQ': 0.9,
}

### databases
automotive_foreground_name = "car_interior_trim"

### processes
aua_pp_primary = 'polypropylene, granulate, primary'
aua_pp_secondary = 'polypropylene, granulate, secondary'
aua_talcum = 'talcum powder production'
aua_softwood = 'softwood powder production'
aua_hemp = 'hemp production'
aua_binding = 'coupling agent production'
aua_tpp_compounding = 'compounding with PP'
aua_spp_compounding = 'compounding with PP'
aua_hpp_compounding = 'compounding with PP'
aua_tpp_drying = 'compound drying, talcum filler'
aua_spp_drying = 'compound drying, softwood filler'
aua_hpp_drying = 'compound drying, hemp filler'
aua_tpp_injection = 'injection moulding of trim'
aua_spp_injection = 'injection moulding of trim'
aua_hpp_injection = 'injection moulding of trim'
aua_use_energy = 'car mass-induced energy use'
aua_pp_incineration = 'polypropylene waste, incineration and energy recovery'
aua_talcum_incineration = 'mineral waste, incineration and energy recovery'
aua_softwood_incineration = 'organic waste, incineration and energy recovery'
aua_hemp_incineration = 'organic waste, incineration and energy recovery'
aua_binding_incineration = 'polypropylene waste, incineration and energy recovery'
aua_tpp_mech_recycling = 'compound shredding and mechanical recycling'
aua_spp_mech_recycling = 'compound shredding and mechanical recycling'
aua_hpp_mech_recycling = 'compound shredding and mechanical recycling'
aua_electricity = 'energy supply, electricity'
aua_heat = 'energy supply, heat'