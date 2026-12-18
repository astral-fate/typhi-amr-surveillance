"""Country -> region grouping (adapted from UN M49 sub-regions, merged to the
groupings conventionally used in typhoid genomic surveillance)."""

REGIONS = {
    "South Asia": ["Bangladesh", "India", "Nepal", "Pakistan", "Sri Lanka"],
    "Southeast Asia": ["Cambodia", "Malaysia", "Myanmar", "Philippines", "Singapore"],
    "East Asia": ["China", "Japan", "Korea", "Taiwan"],
    "Sub-Saharan Africa": ["Burkina Faso", "Gambia", "Ghana", "Kenya", "Malawi", "Namibia", "Niger",
                           "Nigeria", "Rwanda", "Senegal", "South Africa", "Tanzania", "Uganda",
                           "Zambia", "Zimbabwe"],
    "North Africa & Middle East": ["Algeria", "Iraq", "Israel", "Lebanon", "Oman", "Qatar", "Tunisia"],
    "Europe": ["Belgium", "Cyprus", "Denmark", "Estonia", "France", "Germany", "Ireland", "Italy",
               "Netherlands", "Poland", "Portugal", "Romania", "Russia", "Switzerland",
               "United Kingdom", "Kazakhstan"],
    "North America": ["Canada", "USA"],
    "Latin America & Caribbean": ["Argentina", "Brazil", "Chile", "Colombia", "Costa Rica", "Haiti",
                                  "Mexico", "Paraguay", "Peru"],
    "Oceania": ["Australia", "Fiji", "New Zealand", "Papua New Guinea", "Samoa"],
}

country_to_region = {c: r for r, cs in REGIONS.items() for c in cs}

# Typhoid is not endemic in these settings; most isolates are travel-associated.
NON_ENDEMIC = {"United Kingdom", "USA", "Canada", "Australia", "New Zealand", "Belgium", "Cyprus",
               "Denmark", "Estonia", "France", "Germany", "Ireland", "Italy", "Netherlands", "Poland",
               "Portugal", "Romania", "Russia", "Switzerland", "Japan", "Korea", "Taiwan", "Israel",
               "Qatar", "Singapore", "Kazakhstan"}
