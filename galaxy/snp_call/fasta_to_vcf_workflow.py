from bioblend.galaxy import GalaxyInstance

galaxy = GalaxyInstance("usegalaxy.org", key="ec982ea9bb5b20d00397fb862ac06f6f")
libraries = galaxy.libraries.get_libraries()