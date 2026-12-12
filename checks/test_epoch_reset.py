"""An edit and a later full read are separate transitions in M186."""
from random import Random
from test_prefix_work import Measured


def audit():
    n = 8
    c = [e for i in range(n-1) for e in ((i,i+1,1),(i+1,i,1))]
    q = Measured([1]+[0]*(n-2)+[-1],c,Random(187),2)
    ends = []
    for stage in range(4):
        if stage == 2:
            # Artificial reset, independent of the stage exit rule.
            assert any(q.y.values())
            q.y = {v:0 for v in q.y}
        before = q.actions['changes']
        q.init(stage)
        assert before == q.actions['changes']
        assert all(q.last[i] == q.den(i) for i in range(q.m))
        if stage == 1:
            continue  # consecutive reads with no intervening motion
        for _ in range(8):
            options = q.query()
            if not options:
                if q.failure():
                    break
                continue
            q.move(options[0])
            if q.actions['changes'] > before:
                break
        assert q.actions['changes'] > before
        ends.append(q.actions['changes'])
    s = q.actions
    assert s['reads'] == s['phases'] == 4
    print('reads, steps, ticks, cumulative edits',s['reads'],s['steps'],
          s['steps']+s['reads']-1,ends)


if __name__ == '__main__':
    audit()
