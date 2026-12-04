import os

import polars as pl

healpix_ids = [10179, 10307, 10430, 10431, 10180, 10308]

base_path = "/hpc/group/cosmology/OpenUniverse2024/roman_rubin_cats_v1.1.2_faint"

for i, healpix_id in enumerate(healpix_ids):
    path = os.path.join(
        "/hpc/group/cosmology/OpenUniverse2024/roman_rubin_cats_v1.1.2_faint",
        f"pointsource_{healpix_id}.parquet",
    )
    flux_path = os.path.join(
        "/hpc/group/cosmology/OpenUniverse2024/roman_rubin_cats_v1.1.2_faint",
        f"pointsource_flux_{healpix_id}.parquet",
    )
    if i == 0:
        df = pl.read_parquet(path)
        flux_df = pl.read_parquet(flux_path)
        df = df.join(flux_df, on="id", how="left")
    else:
        df_ = pl.read_parquet(path)
        flux_df_ = pl.read_parquet(flux_path)
        df.extend(df_.join(flux_df_, on="id", how="left"))

df.write_parquet("/hpc/dctrl/rg374/joint_pointsources_5sqdegree_healpixels.parquet")
