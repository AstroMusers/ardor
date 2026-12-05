from ardor.Data_Query.Data_Query import Bulk_TESS_lc_Query


def test_bulk_tess_query_reuses_fast_product_classifier(tmp_path, capsys, monkeypatch):
    from unittest.mock import Mock
    from astropy.table import Table
    import ardor.Data_Query.Data_Query as query
    from ardor.Utils.tess_files import is_fast_tess_lightcurve

    monkeypatch.setenv('TDPY_VERBOSITY', '1')
    prefix = 'x' * 24 + f'{123:016d}'
    wrong_target = 'x' * 24 + f'{456:016d}'
    names = [prefix + '-s_lc.fits', prefix + '-a_fast-lc.fits', wrong_target + '-a_fast-lc.fits',
             prefix + '-fast-lc.fits', prefix + '-a_fast-lc.fits.gz', prefix + '-A_FAST-LC.FITS']
    products = Table({'productFilename': names})
    monkeypatch.setattr(query.Observations, 'query_criteria', Mock(return_value=object()))
    monkeypatch.setattr(query.Observations, 'get_product_list', Mock(return_value=products))
    selected = []
    monkeypatch.setattr(query.Observations, 'download_products',
                        lambda row, **kwargs: selected.append(str(row['productFilename'])))
    roots = [tmp_path / 'old', tmp_path / 'new']
    for root in roots:
        root.mkdir()
    monkeypatch.setattr(query, 'is_fast_tess_lightcurve', lambda filename: filename.endswith('a_fast-lc.fits'))
    capsys.readouterr()
    expected = query.Bulk_TESS_lc_Query([1.], [2.], [123], roots[0], ['target'])
    expected_output = capsys.readouterr().out
    expected_selected = selected.copy()
    selected.clear()
    shared = Mock(wraps=is_fast_tess_lightcurve)
    monkeypatch.setattr(query, 'is_fast_tess_lightcurve', shared)
    actual = query.Bulk_TESS_lc_Query([1.], [2.], [123], roots[1], ['target'])
    assert capsys.readouterr().out == expected_output
    assert actual is expected is None
    assert selected == expected_selected == names[:2]
    assert [call.args[0] for call in shared.call_args_list] == names[1:]
    assert not list(roots[0].iterdir()) and not list(roots[1].iterdir())


def test_tess_classifier_imports_without_cycle():
    import subprocess
    import sys

    for first in ('ardor.Data_Query.Data_Query', 'ardor.Utils.Utils'):
        code = f'''
import importlib
importlib.import_module({first!r})
query = importlib.import_module('ardor.Data_Query.Data_Query')
utils = importlib.import_module('ardor.Utils.Utils')
leaf = importlib.import_module('ardor.Utils.tess_files')
assert query.is_fast_tess_lightcurve is utils.is_fast_tess_lightcurve is leaf.is_fast_tess_lightcurve
assert leaf.is_fast_tess_lightcurve('target-a_fast-lc.fits')
'''
        result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
        assert result.returncode == 0, result.stderr


def test_bulk_tess_query_respects_tdpy_verbosity(tmp_path, capsys, monkeypatch):
    download_directory = tmp_path / "downloads"
    download_directory.mkdir()
    (download_directory / "target-a").mkdir()
    arguments = ([1.0], [2.0], [123], download_directory, ["target-a"])

    monkeypatch.setenv("TDPY_VERBOSITY", "0")
    Bulk_TESS_lc_Query(*arguments)
    assert capsys.readouterr().out == ""

    (download_directory / "target-a").mkdir()
    monkeypatch.setenv("TDPY_VERBOSITY", "1")
    Bulk_TESS_lc_Query(*arguments)
    output = capsys.readouterr().out
    assert "The directory already exists!" in output
    assert "The already existing directories are:" in output
    assert "The potential undownloaded files are: []" in output
