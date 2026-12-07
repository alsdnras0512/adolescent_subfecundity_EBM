"""Render the four manuscript figures for one or both languages from archived data."""
import argparse
from pathlib import Path
from shutil import copyfile
import subprocess
import sys


def run(script, *args):
    subprocess.run([sys.executable, str(script), *args], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--language', choices=('en', 'ko', 'both'), default='both')
    language = parser.parse_args().language
    here = Path(__file__).resolve().parent
    repository = here.parent
    first = repository / '03_outputs' / 'fecundability_article_v2' / 'analysis' / 'model1_fixed_ceiling'
    revision = repository / 'revision_dec06'
    run(first / 'make_figure.py', '--language', language)
    if language in ('en', 'both'):
        english = here / 'en'
        english.mkdir(exist_ok=True)
        copyfile(first / 'fig1_en.png', english / 'Figure1.png')
        run(here / 'render_en.py')
    if language in ('ko', 'both'):
        korean = here / 'ko'
        korean.mkdir(exist_ok=True)
        run(revision / 'fig2' / 'plot_curves.py')
        run(revision / 'fig3_tables' / 'make_figure3_three.py')
        for source, name in [
            (first / 'fig1_ko.png', 'Figure1.png'),
            (revision / 'fig2' / 'fig2_40.png', 'Figure2.png'),
            (revision / 'fig3_tables' / '그림3_세_생존조합.png', 'Figure3.png'),
            (revision / 'fig2' / 'fig2_30.png', 'FigureA1.png'),
        ]:
            copyfile(source, korean / name)


if __name__ == '__main__':
    main()
