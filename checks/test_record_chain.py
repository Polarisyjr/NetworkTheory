"""Replay the controlled failure and the zero-start prefix with M227 witnesses."""
from collections import Counter
from unittest.mock import patch
from cones import cones
from test_cone_record import verify
from test_ranked_chain import base, prefix


def main():
    stats = Counter()

    def verified(n,edges,w,ranked):
        assert ranked
        records = []
        tree,counts = cones(n,edges,w,ranked=True,record=records.append)
        checks = verify(n,edges,w,tree,records)
        assert checks['separated'] == counts['separated']
        stats['rows'] += 1
        stats['splits'] += len(records)
        return tree,counts

    with patch.object(base,'USE_RANKED',True), patch.object(base,'cones',verified):
        for run in (base.feedback,lambda: prefix(1024)):
            base.build_family.cache_clear()
            stats.clear()
            run()
            assert stats['rows'] and stats['splits']
            print('verified rows and splits',stats['rows'],stats['splits'])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    main()
