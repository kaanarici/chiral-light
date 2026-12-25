"""Match numerical results to their paragraphs and table rows in each article."""
import sys

from printed.common import HERE, Paper
from printed.diffraction import diffraction
from printed.optics import optics
from printed.films import films
from printed.direction import direction
from printed.twists import twists


def check(papers):
    errors=[]
    for (stem,verify) in [('01_diffraction_archives',diffraction),('02_impostor_films',optics),('03_amplified_films',films),
                          ('04_hidden_handedness',direction),('05_twist_symmetry',twists)]:
        verify(*(Paper(name,papers[name],errors) for name in [stem+'.md',stem+'_supplement.md']))
    return errors


if __name__=='__main__':
    problems=check({p.name:p.read_text() for p in (HERE.parent/'papers').glob('*.md')})
    if problems: sys.exit('\n'.join(problems))
    print('PASS results in five articles and their supplements')
