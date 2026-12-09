# Settings for the BoM frost validation (see README.md)

ENV["RASTERDATASOURCES_PATH"] = get(ENV, "RASTERDATASOURCES_PATH", "c:/Spatial_Data/")

# BoM frost observations (see its README.md); 2012 NicheMapR results kept here
const OBSERVATION_DATASET = raw"C:\Users\mrke\Dropbox\Datasets\bom_frost"
const OBSERVATION_DIRECTORY = joinpath(OBSERVATION_DATASET, "station_days")
const FROST_SITES_FILE = joinpath(OBSERVATION_DATASET, "frost_sites.csv")
const NICHEMAPR_CONFUSION_FILE = joinpath(@__DIR__, "nichemapr_2012", "confusion_results.csv")

const DATA_DIRECTORY = joinpath(@__DIR__, "data")
const BARRA_CACHE_DIRECTORY = joinpath(DATA_DIRECTORY, "barra")
const SILO_CACHE_DIRECTORY = joinpath(DATA_DIRECTORY, "silo")
const CHUNK_DIRECTORY = joinpath(@__DIR__, "outputs", "chunks")
const OUTPUT_DIRECTORY = joinpath(@__DIR__, "outputs")

const SIMULATION_YEARS = 1990:2009
const CHUNK_YEARS = 5

# Frost criteria
const SCREEN_FROST_THRESHOLD = 2.0       # °C, screen Tmin rule
const TERRESTRIAL_FROST_THRESHOLD = -1.0 # °C, BoM terrestrial-minimum frost index
const OBSERVATION_HOUR = 9               # local clock time
const WINDOW_START_HOUR = 18             # previous day, local clock time
const VISIBLE_FROST_THRESHOLD = 0.01     # kg/m², standing frost an observer can see
const FROST_SEASON_MONTHS = 4:11
const MINIMUM_COLD_NIGHTS_FOR_REPORTING = 5  # cold nights in a year with no frost report → reporting lapse

# Surface (2012 NicheMapR settings) and heights
const SURFACE_ALBEDO = 0.15
const ROUGHNESS_HEIGHT = 0.00268   # m
const LOCAL_AIR_HEIGHT = 0.005     # m, NicheMapR TALOC
const THERMOMETER_HEIGHT = 0.03    # m, terrestrial thermometer on grass tips
const SCREEN_HEIGHT = 1.2          # m
const REFERENCE_HEIGHT = 2.0       # m
const GRASS_HEIGHT = 0.04          # m, BoM grass cut to 25–50 mm
const GRASS_LEAF_AREA_INDEX = 1.5
const MINIMUM_WIND_SPEED = 0.1     # m/s at 2 m
const BOM_WIND_HEIGHT = 10.0        # m, BoM synoptic anemometer
const MINIMUM_WIND_PAIRS = 365      # BARRA-station pairs to map wind at a synoptic hour

# Pilot stations
const PILOT_STATIONS = [89085, 61051]  # Ararat, Murrurundi
