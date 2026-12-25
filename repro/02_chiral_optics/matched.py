"""All distinct operating points under the frozen veto and repeat rules.

A film is called active when its score is strictly above the threshold. The two named operating points give the best
recall of ordinary active films with one and with no false call among the 240 weak twists. Their thresholds are scores
of individual films, so use them unrounded: a rounded-down value lets that film through again."""
import json
from collections import Counter, defaultdict
from pathlib import Path

# Retain the published examples as well as every score at which a call changes.
EXAMPLES = (.00032, .001, .001438, .0015)


def sweep(rows):
    out = []
    for screen in ('finished', 'growth'):
        drops = defaultdict(Counter)
        counts = Counter(weak=0, negative=0, active=0, faint=0)
        for row in rows:
            v = row[screen]
            veto = v['spread'] > .028 if screen == 'growth' else v['scale'] > .045
            a, b = v['repeats']
            score = abs(a+b)/2
            eligible = not veto and score > .75*abs(a-b)
            call = 'twist' if veto else 'K' if eligible and score > .00032 else 'LD'
            if call != v['decision']:
                raise ValueError(f"Frozen decision mismatch at {row['sha256']}")
            if eligible:
                group = ('weak' if row['cohort'] == 'weak' else
                         'negative' if row['truth'] != 'K' else row['kind'])
                counts[group] += 1
                drops[score][group] += 1
        # A strict comparison removes all ties at the threshold itself.
        for threshold in sorted({0., *drops, *EXAMPLES}):
            counts.subtract(drops[threshold])
            out.append(dict(threshold=threshold, screen=screen, **counts))
    return sorted(out, key=lambda x: (x['threshold'], x['screen']))


def matched(points, weak_false_calls):
    return {screen: max((r for r in points if r['screen'] == screen and r['weak'] == weak_false_calls),
                        key=lambda r: (r['active'], -r['negative'], -r['threshold']))
            for screen in ('finished', 'growth')}


if __name__ == '__main__':
    path = Path(__file__).parent / 'evidence' / 'benchmark.json'
    points = sweep(json.loads(path.read_text())['records'])
    print(json.dumps(dict(one_weak_false_call=matched(points, 1), no_weak_false_call=matched(points, 0), sweep=points), indent=2))
