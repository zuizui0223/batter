CREATE TABLE foraging_strategy (
    species TEXT PRIMARY KEY NOT NULL REFERENCES species(species),
    foraging_stratum TEXT NOT NULL CHECK (foraging_stratum IN ('A','Ar','G','S')),
    dphy_plant REAL NOT NULL CHECK (dphy_plant BETWEEN 0 AND 100),
    dphy_vertebrate REAL NOT NULL CHECK (dphy_vertebrate BETWEEN 0 AND 100),
    dphy_invertebrate REAL NOT NULL CHECK (dphy_invertebrate BETWEEN 0 AND 100),
    split_source INTEGER NOT NULL CHECK (split_source IN (0,1)),
    source_id TEXT NOT NULL REFERENCES sources,
    CHECK (abs(dphy_plant+dphy_vertebrate+dphy_invertebrate-100) < 0.000001)
);
CREATE TABLE native_capture_strata (
    panel_id TEXT NOT NULL REFERENCES panels,
    species TEXT NOT NULL REFERENCES species,
    stratum TEXT NOT NULL CHECK (stratum IN ('lower','middle','upper')),
    count INTEGER NOT NULL CHECK (typeof(count)='integer' AND count>=0),
    height_lo_m REAL NOT NULL CHECK (height_lo_m>=0),
    height_hi_m REAL CHECK (height_hi_m>height_lo_m),
    effort_m2_hour REAL NOT NULL CHECK (effort_m2_hour>0),
    source_species TEXT NOT NULL,
    source_id TEXT NOT NULL REFERENCES sources,
    source_line INTEGER NOT NULL CHECK(source_line>=2),
    geometry_source_id TEXT NOT NULL REFERENCES sources,
    citation TEXT NOT NULL,
    PRIMARY KEY (panel_id,species,stratum),
    UNIQUE (source_id,source_line,stratum)
);
CREATE TABLE acoustic_gedi_profile (
    forest TEXT PRIMARY KEY NOT NULL REFERENCES sites,
    profile_status TEXT NOT NULL,
    grid_row INTEGER, grid_col INTEGER, gedi_min_count INTEGER,
    latitude REAL, longitude REAL, coordinate_grain TEXT,
    primary_index REAL, alternative_index REAL,
    source_id TEXT NOT NULL REFERENCES sources,
    CHECK ((primary_index IS NULL)=(alternative_index IS NULL)),
    CHECK ((profile_status='EXACT_CONTAINING_CELL_AT_DOCUMENTED_COORDINATE')=(primary_index IS NOT NULL))
);
CREATE TABLE gedi_profile_band (
    forest TEXT NOT NULL REFERENCES acoustic_gedi_profile,
    height_lo_m INTEGER NOT NULL CHECK (height_lo_m>=0 AND height_lo_m<80 AND height_lo_m%5=0),
    height_hi_m INTEGER NOT NULL CHECK (height_hi_m=height_lo_m+5),
    pavd REAL NOT NULL CHECK (pavd>=0),
    shots INTEGER NOT NULL CHECK (shots>0),
    PRIMARY KEY (forest,height_lo_m)
);
CREATE INDEX layer_species_panel ON layer_counts(species,panel_id);
CREATE INDEX native_species_panel ON native_capture_strata(species,panel_id);
CREATE INDEX trait_by_name ON traits_long(trait,species);
CREATE VIEW taxon_scope AS
SELECT t.species,
       s.species IS NOT NULL AS in_focal_roster,
       EXISTS (SELECT 1 FROM layer_counts l WHERE l.species=t.species) AS in_layer_inventory,
       EXISTS (SELECT 1 FROM layer_counts l WHERE l.species=t.species AND l.records>0)
       OR EXISTS (SELECT 1 FROM native_capture_strata n WHERE n.species=t.species AND n.count>0)
       AS has_positive_layer_record
FROM taxa t LEFT JOIN species s USING(species);
CREATE VIEW site_vegetation AS
SELECT s.forest,coalesce(s.gedi12km_profile,g.primary_index) AS gedi12km_profile,
       coalesce(s.gedi12km_alternative,g.alternative_index) AS gedi12km_alternative,
       CASE WHEN s.gedi12km_profile IS NOT NULL THEN 'vegetation_sites'
            WHEN g.primary_index IS NOT NULL THEN g.source_id END AS index_source_id,
       g.profile_status AS acoustic_profile_status
FROM sites s LEFT JOIN acoustic_gedi_profile g USING(forest);
-- A campaign appears in exactly one representation. Legacy ratio = high effort / low effort.
CREATE VIEW capture_strata AS
SELECT n.panel_id,p.forest,p.condition,n.species,n.stratum,n.count,
       n.height_lo_m,n.height_hi_m,1.0 AS relative_effort,n.effort_m2_hour,
       'native_three_layer' AS representation,n.source_id,n.geometry_source_id
FROM native_capture_strata n JOIN panels p USING(panel_id)
UNION ALL
SELECT l.panel_id,l.forest,l.condition,l.species,b.stratum,
       CASE b.i WHEN 0 THEN l.low ELSE l.high END,
       json_extract(m.bands_m,'$['||b.i||'][0]'),json_extract(m.bands_m,'$['||b.i||'][1]'),
       CASE b.i WHEN 0 THEN 1.0 ELSE l.effort_ratio END,NULL,'archived_two_layer',l.source_id,m.source_id
FROM layer_counts l CROSS JOIN (SELECT 0 i,'lower' stratum UNION ALL SELECT 1,'upper') b
LEFT JOIN multistratum_counts m ON (m.forest,m.condition,m.species)=(l.forest,l.condition,l.species)
                                  AND json_array_length(m.bands_m)=2
WHERE l.method='capture' AND NOT EXISTS
      (SELECT 1 FROM native_capture_strata n WHERE n.panel_id=l.panel_id);

-- Preserve every two-layer source row, including explicit zeros and missing counts.
CREATE VIEW layer_ecology AS
SELECT l.*,s.body_mass,s.aspect_ratio,s.wing_loading,s.peak_frequency,s.call_duration,
       s.call_bandwidth,s.in_tree_126,s.in_tree_expanded_123,
       f.foraging_stratum,f.dphy_plant,f.dphy_vertebrate,f.dphy_invertebrate,f.split_source,
       v.gedi12km_profile,v.gedi12km_alternative,v.index_source_id AS vegetation_source_id
FROM layer_counts l
JOIN species s USING(species)
LEFT JOIN foraging_strategy f USING(species)
JOIN site_vegetation v USING(forest);

CREATE TABLE phylo_draw_archive (
    tree_set TEXT PRIMARY KEY NOT NULL,
    source_id TEXT UNIQUE NOT NULL REFERENCES sources,
    n_tips INTEGER NOT NULL CHECK (n_tips>1),
    n_draws INTEGER NOT NULL CHECK (n_draws>0),
    npz BLOB NOT NULL
);
-- Symmetric matrix stored once, including its diagonal. Unit root depth, averaged across draws.
CREATE TABLE phylo_bm_covariance (
    tree_set TEXT NOT NULL REFERENCES phylo_draw_archive,
    species_a TEXT NOT NULL REFERENCES species,
    species_b TEXT NOT NULL REFERENCES species,
    covariance REAL NOT NULL CHECK (covariance BETWEEN 0 AND 1),
    PRIMARY KEY (tree_set,species_a,species_b),
    CHECK (species_a<=species_b),
    CHECK (species_a<>species_b OR covariance=1)
);
