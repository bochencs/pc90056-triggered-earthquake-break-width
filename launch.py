"""Stage the full crosswalk next to a byte-identical copy of the locked loader."""
import importlib.util
import shutil
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

with TemporaryDirectory() as directory:
    loader = Path(directory) / 'law.py'
    shutil.copyfile('law.py', loader)
    shutil.copyfile('crosswalk.csv', loader.with_name('linked_ml.csv'))
    spec = importlib.util.spec_from_file_location('law', loader)
    module = importlib.util.module_from_spec(spec)
    sys.modules['law'] = module
    spec.loader.exec_module(module)
    import evaluate

    if __name__ == '__main__':
        evaluate.execute()
