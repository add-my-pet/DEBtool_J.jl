# References
# Heijnen JJ, Roels JA (1981) A macroscopic model describing yield and maintenance
#   relationships in aerobic fermentation processes. Biotechnol Bioeng 23:739–763.
#   doi:10.1002/bit.260230407
# Heijnen JJ, van Dijken JP (1992) In search of a thermodynamic description of biomass
#   yields for the chemotrophic growth of microorganisms. Biotechnol Bioeng 39:833–858.
#   doi:10.1002/bit.260390806
# Jusup M, Kearney MR (2024) The untapped power of a general theory of organismal
#   metabolism. arXiv:2408.13998. doi:10.48550/arXiv.2408.13998
# Kooijman SALM (2010) Dynamic Energy Budget Theory for Metabolic Organisation, 3rd edn.
#   Cambridge University Press, Cambridge.
# Roels JA (1983) Energetics and Kinetics in Biotechnology. Elsevier Biomedical Press, Amsterdam.
# Silva CA, Annamalai K (2009) Entropy generation and human aging: lifespan entropy and
#   effect of diet composition and caloric restriction diets. J Thermodyn 2009:186723.
#   doi:10.1155/2009/186723
# Withers PC (1992) Comparative Animal Physiology. Saunders College Publishing, Fort Worth.

"""
    AbstractNitrogenWaste

Abstract supertype for the form in which nitrogen is excreted.

Each subtype defines the chemistry of its N-waste, per C-atom
(per N-atom for ammonia, which has no carbon):

- `composition(waste)`: chemical indices `(; C, H, O, N)`
- `chemical_potential(waste)`: J/mol, from synthesis out of NH₃ (Withers 1992, p. 119)
- `combustion_enthalpy(waste)`: J/mol, enthalpy of combustion to CO₂, H₂O(l) and N₂,
    from standard enthalpies of formation

Define a new subtype with these three methods to use another N-waste.
"""
abstract type AbstractNitrogenWaste end

"""
    Ammonoletic <: AbstractNitrogenWaste

Excretes ammonia, NH₃.
"""
struct Ammonoletic <: AbstractNitrogenWaste end
"""
    Ureotelic <: AbstractNitrogenWaste

Excretes urea, CH₄ON₂.
"""
struct Ureotelic <: AbstractNitrogenWaste end
"""
    Uricotelic <: AbstractNitrogenWaste

Excretes uric acid, C₅H₄O₃N₄, given per C-atom.
"""
struct Uricotelic <: AbstractNitrogenWaste end

composition(::Ammonoletic) = (; C=0.0, H=3.0, O=0.0, N=1.0)
composition(::Ureotelic) = (; C=1.0, H=4.0, O=1.0, N=2.0)
composition(::Uricotelic) = (; C=1.0, H=0.8, O=0.6, N=0.8)

chemical_potential(::Ammonoletic) = 0.0u"J/mol"
chemical_potential(::Ureotelic) = 122e3u"J/mol"
chemical_potential(::Uricotelic) = 244e3u"J/mol" / 5 # per C-atom: C₅H₄O₃N₄ has 5

combustion_enthalpy(::Ammonoletic) = 382805.0u"J/mol"
combustion_enthalpy(::Ureotelic) = 631890.0u"J/mol"
combustion_enthalpy(::Uricotelic) = 384238.0u"J/mol"

# Enthalpy of combustion and chemical potential (Gibbs energy of combustion) of organic
# compounds, estimated by multiple linear regression on their chemical indices n_C, n_H,
# n_O, n_N (Jusup & Kearney 2024). The regressions were fitted to the molar Gibbs
# energies and enthalpies of combustion to CO₂, H₂O(l) and N₂ of CO₂, H₂O, NH₃, urea,
# uric acid, glucose, palmitic acid and the 20 amino acids, calculated from standard
# Gibbs energies and enthalpies of formation, as in the Gibbs energy and enthalpy
# balances of Heijnen & Roels (1981) and Heijnen & van Dijken (1992), whose tables give
# these values for biomass, common substrates and minerals. Average amino acid and
# biomass compositions are from Silva & Annamalai (2009) and Roels (1983).
# Coefficients are J/mol per atom of C, H, O, N, per C-atom of the compound.
const COMBUSTION_ENTHALPY_PER_ATOM = SVector(4.3284, 1.0994, -2.0915, -0.1510) .* 1e5u"J/mol"
const CHEMICAL_POTENTIAL_PER_ATOM = SVector(4.3842, 0.9823, -1.8176, 0.0593) .* 1e5u"J/mol"

# Molar masses of C, H, O and N. Multiply a chemical-index matrix by these to get
# the molar masses of its compounds. Standard atomic weights (IUPAC, abridged):
const ELEMENT_MOLAR_MASSES = SVector(12.011, 1.008, 15.999, 14.007) .* 1u"g/mol"
# Rounded to integers, as in DEBtool_M and add-my-pet:
const ELEMENT_MOLAR_MASSES_INTEGER = SVector(12.0, 1.0, 16.0, 14.0) .* 1u"g/mol"

"""
    combustion_enthalpy(n_O::AbstractMatrix)
    combustion_enthalpy(n::AbstractVector)

Enthalpies of combustion (J/mol) of organic compounds, estimated from their chemical
indices `n = [n_C, n_H, n_O, n_N]`. For the `n_O` matrix, with compounds in columns,
returns one enthalpy per compound.
"""
combustion_enthalpy(n::AbstractVector) = sum(COMBUSTION_ENTHALPY_PER_ATOM .* n)
combustion_enthalpy(n_O::AbstractMatrix) = n_O' * COMBUSTION_ENTHALPY_PER_ATOM

"""
    chemical_potential(n::AbstractVector)
    hydrogen_index(n::AbstractVector, mu)

`chemical_potential` estimates the chemical potential (J/mol) of an organic compound
from its chemical indices `n = [n_C, n_H, n_O, n_N]`. `hydrogen_index` inverts this,
giving the `n_H` consistent with a stated chemical potential `mu`, so that heat
computed from the chemical indices agrees with that potential.
"""
chemical_potential(n::AbstractVector) = sum(CHEMICAL_POTENTIAL_PER_ATOM .* n)
function hydrogen_index(n::AbstractVector, mu)
    a = CHEMICAL_POTENTIAL_PER_ATOM
    return (mu - a[1] * n[1] - a[3] * n[3] - a[4] * n[4]) / a[2]
end

function defaultchemistry(phylum, class;
    d_V=default_d_V(phylum, class) # see comments on section 3.2.1 of Kooijman (2010)
)
    d_V_unitless = ustrip(u"g/cm^3", d_V)
    # specific densites and N-waste based on taxonomy
    (; n_CN, n_HN, n_ON, n_NN, mu_N, h_N) = default_N_waste(phylum, class)


    return (;
        # specific densities; multiply free by d_V to convert to vector if necessary
        d_X=Const(d_V_unitless; units=u"g/cm^3", label="specific density of food"), 
        d_V=Const(d_V_unitless; units=u"g/cm^3", label="specific density of structure"), 
        d_E=Const(d_V_unitless; units=u"g/cm^3", label="specific density of reserve"), 
        d_P=Const(d_V_unitless; units=u"g/cm^3", label="specific density of faeces"),

        # chemical potentials from Kooijman (2010) Table 4.2
        mu_X=Const(525000; units=u"J/ mol", label="chemical potential of food"), 
        mu_V=Const(500000; units=u"J/ mol", label="chemical potential of structure"), 
        mu_E=Const(550000; units=u"J/ mol", label="chemical potential of reserve"), 
        mu_P=Const(480000; units=u"J/ mol", label="chemical potential of faeces"), 

        # chemical potential of minerals
        mu_C=Const(0.0;    units=u"J/ mol", label="chemical potential of CO₂"), 
        mu_H=Const(0.0;    units=u"J/ mol", label="chemical potential of H₂O"), 
        mu_O=Const(0.0;    units=u"J/ mol", label="chemical potential of O₂"), 
        mu_N=Const(mu_N;   units=u"J/ mol", label="chemical potential of N-waste"), 

        # enthalpy of combustion of N-waste (those of the organics are computed from
        # their chemical indices; those of CO₂, H₂O and O₂ are zero)
        h_N=Const(h_N;     units=u"J/ mol", label="enthalpy of combustion of N-waste"),

        # chemical indices for water-free organics from Kooijman (2010) Fig 4.15 (excluding contributions of H and O atoms from water)
        # food
        n_CX=Const(1.0;    units=nothing, label="chem. index of carbon in food"), # C/C = 1 by definition
        n_HX=Const(1.8;    units=nothing, label="chem. index of hydrogen in food"),
        n_OX=Const(0.5;    units=nothing, label="chem. index of oxygen in food"),
        n_NX=Const(0.15;   units=nothing, label="chem. index of nitrogen in food"),
        # structure
        n_CV=Const(1.0;    units=nothing, label="chem. index of carbon in structure"), # n_CV = 1 by definition
        n_HV=Const(1.8;    units=nothing, label="chem. index of hydrogen in structure"),
        n_OV=Const(0.5;    units=nothing, label="chem. index of oxygen in structure"),
        n_NV=Const(0.15;   units=nothing, label="chem. index of nitrogen in structure"),
        # reserve
        n_CE=Const(1.0;    units=nothing, label="chem. index of carbon in reserve"),   # n_CE = 1 by definition
        n_HE=Const(1.8;    units=nothing, label="chem. index of hydrogen in reserve"),
        n_OE=Const(0.5;    units=nothing, label="chem. index of oxygen in reserve"),
        n_NE=Const(0.15;   units=nothing, label="chem. index of nitrogen in reserve"),
        # faeces
        n_CP=Const(1.0;    units=nothing, label="chem. index of carbon in faeces"),    # n_CP = 1 by definition
        n_HP=Const(1.8;    units=nothing, label="chem. index of hydrogen in faeces"),
        n_OP=Const(0.5;    units=nothing, label="chem. index of oxygen in faeces"),
        n_NP=Const(0.15;   units=nothing, label="chem. index of nitrogen in faeces"),  

        # chemical indices for minerals from Kooijman (2010)
        # CO₂ 
        n_CC=Const(1.0;    units=nothing, label="chem. index of carbon in CO₂"), 
        n_HC=Const(0.0;    units=nothing, label="chem. index of hydrogen in CO₂"),
        n_OC=Const(2.0;    units=nothing, label="chem. index of oxygen in CO₂"),
        n_NC=Const(0.0;    units=nothing, label="chem. index of nitrogen in CO₂"),
        # H₂O
        n_CH=Const(0.0;    units=nothing, label="chem. index of carbon in H₂O"), 
        n_HH=Const(2.0;    units=nothing, label="chem. index of hydrogen in H₂O"),
        n_OH=Const(1.0;    units=nothing, label="chem. index of oxygen in H₂O"),
        n_NH=Const(0.0;    units=nothing, label="chem. index of nitrogen in H₂O"),
        # O₂
        n_CO=Const(0.0;    units=nothing, label="chem. index of carbon in O₂"),   
        n_HO=Const(0.0;    units=nothing, label="chem. index of hydrogen in O₂"),
        n_OO=Const(2.0;    units=nothing, label="chem. index of oxygen in O₂"),
        n_NO=Const(0.0;    units=nothing, label="chem. index of nitrogen in O₂"),
        # N-waste; multiply free by par to convert to vector if necessary
        n_CN=Const(n_CN;   units=nothing, label="chem. index of carbon in N-waste"),   # n_CN = 0 or 1 by definition
        n_HN=Const(n_HN;   units=nothing, label="chem. index of hydrogen in N-waste"),
        n_ON=Const(n_ON;   units=nothing, label="chem. index of oxygen in N-waste"),
        n_NN=Const(n_NN;   units=nothing, label="chem. index of nitrogen in N-waste"),
    )
end

"""
    default_N_waste(phylum::String, class::String)

Default nitrogen waste stoichiometry and energetics for a phylum and class.

Returns a `NamedTuple` with `(; n_CN, n_HN, n_ON, n_NN, mu_N, h_N)`,
values without units (J/mol for `mu_N` and `h_N`).
"""
default_N_waste(phylum, class) = N_waste_parameters(N_waste_type(phylum, class))

function N_waste_parameters(waste::AbstractNitrogenWaste)
    (; C, H, O, N) = composition(waste)
    return (; n_CN=C, n_HN=H, n_ON=O, n_NN=N,
        mu_N=ustrip(u"J/mol", chemical_potential(waste)),
        h_N=ustrip(u"J/mol", combustion_enthalpy(waste)),
    )
end

function N_waste_type(phylum, class)
    return if phylum == "Porifera"
        Ammonoletic()
    elseif phylum in ("Ctenophora", "Cnidaria")                              # Radiata
        Ammonoletic()
    elseif phylum == "Xenacoelomorpha"                          
        Ammonoletic()
    elseif phylum == "Gastrotricha"                                          # Platyzoa
        Ammonoletic()
    elseif phylum == "Rotifera"
        Ammonoletic()
    elseif phylum in ("Platyhelminthes", "Nemertea", "Acanthocephala", "Chaetognatha")
        Ammonoletic()
    elseif phylum in ("Bryozoa", "Entoprocta", "Phoronida", "Brachiopoda")   # Spiralia 
        Ammonoletic()
    elseif phylum == "Annelida" # terrestrial species are ureotelic, aquatic ones ammonoletic
        if class == "Clitellata"
            Ureotelic()
        else
            Ammonoletic()
        end
    elseif phylum == "Sipuncula"
        Ammonoletic()
    elseif phylum == "Mollusca" # terrestrial species are ureotelic
        Ammonoletic()
    elseif phylum in ("Tardigrada", "Priapulida", "Nematoda")                # Ecdysozoa
        Ammonoletic()
    elseif phylum == "Arthropoda" # terrestrial species are uricotelic, aquatic ones ammonoletic 
        if class in ("Arachnida","Entognatha","Insecta")
            Uricotelic()
        else
            Ammonoletic()
        end
    elseif phylum in ("Echinodermata","Hemichordata")                        # Deuterostomata
        Ammonoletic()
    elseif phylum == "Chordata"
        if class in ("Leptocardii","Appendicularia","Thaliacea","Ascidiacea")
            Ammonoletic()
        elseif class in ("Myxini","Cephalaspidomorphi")
            Ammonoletic()
        elseif class in ("Chondrichthyes","Elasmobranchii")
            Ureotelic()
        elseif class == "Actinopterygii"
            Ammonoletic()
        elseif class == "Sarcopterygii"
            Ureotelic()
        elseif class == "Amphibia"
            Ureotelic() # ammonoletic in water 
        elseif class == "Reptilia"
            Uricotelic()
            # crocs and aquatic snakes partly ammonoletic, 
            # turtles and leguanas partly ureotelic
        elseif class == "Aves"
            Uricotelic()
        elseif class == "Mammalia"
            Ureotelic()
        end
    else
        @warn "get_N_waste: taxon $phylum $class could not be identified: using `Ammonoletic()`"
        Ammonoletic()
    end
end

function default_d_V(phylum, class)
    d_V = if phylum == "Porifera"
        0.0587 # ash-free dry
    elseif phylum in ("Ctenophora", "Cnidaria")                  # Radiata
        0.02
    elseif phylum == "Xenacoelomorpha"                           # Platyzoa
        0.05
    elseif phylum == "Gastrotricha"                              # Platyzoa
        0.05
    elseif phylum == "Rotifera"
        0.06
    elseif phylum in ("Platyhelminthes", "Nemertea", "Acanthocephala", "Chaetognatha")
        0.07
    elseif phylum in ("Bryozoa", "Entoprocta", "Phoronida", "Brachiopoda") # Spiralia 
        0.07
    elseif phylum == "Annelida"
        0.16
    elseif phylum == "Sipuncula"
        0.11
    elseif phylum == "Mollusca"
        if class == "Cephalopoda"
            0.21
        elseif class == "Gastropoda"
            0.15
        elseif class == "Bivalvia"
            0.09
        else
            0.1
        end
    elseif phylum in ("Tardigrada", "Priapulida", "Nematoda") # Ecdysozoa
        0.07
    elseif phylum == "Arthropoda"
        if class == "Insecta"
            0.17 # 0.27 is possibly better
        else
            0.17
        end
    elseif phylum == "Echinodermata"                           # Deuterostomata
        0.09 # (AFDW)
    elseif phylum == "Hemichordata"
        0.07
    elseif phylum == "Chordata"
        if class in ("Mammalia", "Reptilia")
            0.3
        elseif class in ("Aves", "Amphibia")
            0.28
        elseif class in ("Chondrichthyes", "Elasmobranchii", "Actinopterygii", "Sarcopterygii")
            0.2
        elseif class == "Myxini"
            0.17
        elseif class == "Cephalaspidomorphi"
            0.125
        elseif class == "Appendicularia"
            0.045
        elseif class == "Thaliacea"
            0.08
        elseif class == "Ascidiacea"
            0.06
        elseif class == "Leptocardii"
            0.06  
        end 
    else
        @warn "get_d_V: taxon could not be identified, using 0.1 g/cm^3"
        0.1
    end
    return d_V * u"g/cm^3"
end
