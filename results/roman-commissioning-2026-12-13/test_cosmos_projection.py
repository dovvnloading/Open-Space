"""Two fabricated catalog frames exercise projection without PyArrow or data."""
import contextlib
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch


HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("roman_projection_test", HERE / "cosmos_screen.py")
screen = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(screen)


class ProjectionTests(unittest.TestCase):
    def test_disk_staging_and_empty_coverage_keep_metadata_and_portable_paths(self):
        for empty in (False, True):
            with self.subTest(empty=empty), tempfile.TemporaryDirectory() as tmp:
                root, cache, output = (Path(tmp) / name for name in ("state", "cache", "external-projections"))
                root.mkdir()
                cache.mkdir()
                (root / "receipts" / "catalogs").mkdir(parents=True)
                (root / "cosmos_config.json").write_text(json.dumps({"filters": ["F062"], "duplicate_radius_arcsec": 0.15}))
                products = [{"filename": f"synthetic-{i}.parquet"} for i in range(2)]
                (root / "cosmos_catalog_plan.json").write_text(json.dumps({"products": products}))
                for product in products:
                    body = b"synthetic framing only"
                    (cache / product["filename"]).write_bytes(body)
                    (root / "receipts" / "catalogs" / (product["filename"] + ".json")).write_text(json.dumps({
                        "complete": True, "sha256": hashlib.sha256(body).hexdigest()
                    }))
                frame = screen.pd.DataFrame({name: [1.0, 2.0] for name in screen.FIELDS})
                frame["ra"] = [float("nan"), float("nan")] if empty else [10.0, 10.001]
                frame["dec"] = [20.0, 20.001]
                frame["x_centroid"] = frame["y_centroid"] = 100.0
                metadata = {
                    "roman.meta.telescope": "ROMAN", "roman.meta.program.category": "COM",
                    "roman.meta.model_type": "MosaicSourceCatalogModel",
                    "roman.meta.coadd_info.time_first": "2026-10-24T00:00:00",
                    "roman.meta.coadd_info.time_last": "2026-10-24T00:00:01",
                    "roman.meta.instrument.optical_element": "F062",
                    "roman.meta.observation.exposure_grouping": "synthetic-visit",
                    "roman.meta.resample.members.0": "synthetic-parent-0",
                    "roman.meta.wcsinfo.image_shape.1": "1000",
                    "roman.meta.wcsinfo.image_shape.0": "1000",
                    "roman.meta.wcsinfo.skycell_name": "synthetic-cell",
                }
                schema = types.SimpleNamespace(
                    names=list(frame.columns),
                    metadata={key.encode(): value.encode() for key, value in metadata.items()},
                    field=lambda name: types.SimpleNamespace(metadata={b"unit": b"nJy"}))
                table = types.SimpleNamespace(schema=schema, num_rows=len(frame), to_pandas=lambda: frame.copy())
                parquet = types.ModuleType("pyarrow.parquet")
                parquet.read_schema = lambda path: schema
                parquet.read_metadata = lambda path: types.SimpleNamespace(num_rows=len(frame))
                parquet.read_table = lambda path, columns: table if columns == screen.FIELDS else None
                arrow = types.ModuleType("pyarrow")
                arrow.parquet = parquet
                with patch.object(screen, "ROOT", root), patch.dict(sys.modules, {
                    "pyarrow": arrow, "pyarrow.parquet": parquet
                }), contextlib.redirect_stdout(io.StringIO()):
                    screen.project(cache, output)
                manifest = json.loads((root / "cosmos_projection_manifest.json").read_text())
                visit = manifest["visits"][0]
                self.assertEqual(visit["raw_rows"], 0 if empty else 4)
                self.assertEqual(visit["deduplicated_rows"], 0 if empty else 2)
                self.assertEqual(visit["time_first"], metadata["roman.meta.coadd_info.time_first"])
                self.assertEqual(Path(visit["file"]).parent, output)
                self.assertEqual(screen.digest(visit["file"]), visit["sha256"])
                self.assertFalse((output / ".product-projections").exists())
                self.assertIn("screen_code_sha256", manifest)

    def test_mixed_schema_preserves_unknown_quality_and_all_products(self):
        with tempfile.TemporaryDirectory() as tmp:
            root, cache, output = (Path(tmp) / name for name in ("state", "cache", "projections"))
            root.mkdir()
            cache.mkdir()
            (root / "receipts" / "catalogs").mkdir(parents=True)
            screen.write_json(root / "cosmos_config.json", {"filters": ["F062"], "duplicate_radius_arcsec": .15})
            products = [{"filename": f"synthetic-{i}.parquet"} for i in range(2)]
            screen.write_json(root / "cosmos_catalog_plan.json", {"products": products})
            tables = {}
            for i, product in enumerate(products):
                body = b"synthetic framing only"
                name = product["filename"]
                (cache / name).write_bytes(body)
                screen.write_json(root / "receipts" / "catalogs" / (name + ".json"),
                                  {"complete": True, "sha256": hashlib.sha256(body).hexdigest()})
                frame = screen.pd.DataFrame({field: [0.0] for field in screen.FIELDS})
                frame["label"], frame["ra"], frame["dec"] = i, 10.0 + i * .001, 20.0
                frame["x_centroid"] = frame["y_centroid"] = 100.0
                if i:
                    frame = frame.drop(columns=["image_flags2", *screen.OPTIONAL_PSF_FIELDS])
                meta = {
                    "roman.meta.telescope": "ROMAN", "roman.meta.program.category": "COM",
                    "roman.meta.model_type": "MosaicSourceCatalogModel",
                    "roman.meta.coadd_info.time_first": "2026-10-24T00:00:00",
                    "roman.meta.coadd_info.time_last": "2026-10-24T00:00:01",
                    "roman.meta.instrument.optical_element": "F062",
                    "roman.meta.observation.exposure_grouping": "synthetic-visit",
                    "roman.meta.resample.members.0": "synthetic-parent-0",
                    "roman.meta.wcsinfo.image_shape.1": "1000",
                    "roman.meta.wcsinfo.image_shape.0": "1000",
                    "roman.meta.wcsinfo.skycell_name": "synthetic-cell",
                }
                schema = types.SimpleNamespace(
                    names=list(frame.columns), metadata={k.encode(): v.encode() for k, v in meta.items()},
                    field=lambda field: types.SimpleNamespace(metadata={b"unit": b"nJy"}))
                tables[name] = types.SimpleNamespace(schema=schema, num_rows=len(frame), to_pandas=lambda f=frame: f.copy())
            parquet, arrow = types.ModuleType("pyarrow.parquet"), types.ModuleType("pyarrow")
            parquet.read_schema = lambda path: tables[path.name].schema
            parquet.read_metadata = lambda path: types.SimpleNamespace(num_rows=tables[path.name].num_rows)

            def read_table(path, columns):
                table = tables[path.name]
                self.assertTrue(set(columns).issubset(table.schema.names))
                return table

            parquet.read_table, arrow.parquet = read_table, parquet
            with patch.object(screen, "ROOT", root), patch.dict(sys.modules, {
                "pyarrow": arrow, "pyarrow.parquet": parquet
            }), contextlib.redirect_stdout(io.StringIO()):
                screen.project(cache, output)
                manifest = json.loads((root / "cosmos_projection_manifest.json").read_text())
                self.assertEqual(manifest["input_product_count"], 2)
                self.assertEqual([row["rows"] for row in manifest["products"]], [1, 1])
                self.assertEqual(manifest["products"][1]["missing_quality_columns"], ["image_flags2"])
                self.assertEqual(manifest["products"][1]["unknown_quality_rows"], 1)
                projected = screen.pd.read_csv(manifest["visits"][0]["file"])
                self.assertEqual(len(projected), 2)
                self.assertEqual(projected.image_flags2.tolist(), [0, -1])
                self.assertEqual(projected.quality_metadata_complete.tolist(), [True, False])
                self.assertTrue(projected.loc[1, list(screen.OPTIONAL_PSF_FIELDS)].isna().all())
                # A required measurement cannot be silently synthesized.
                tables["synthetic-1.parquet"].schema.names.remove("aper04_flux")
                with self.assertRaisesRegex(ValueError, "synthetic-1.parquet.*aper04_flux"):
                    screen.project(cache, root / "missing-measurement")


if __name__ == "__main__":
    unittest.main()
