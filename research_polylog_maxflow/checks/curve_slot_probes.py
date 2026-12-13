"""Joint GF(2) probes of an ordered final-layer equality table."""
from collections import defaultdict


def slot_order(n):
    return list(range(0, 2*n, 2)) + list(range(1, 2*n, 2))


def bits(n, d):
    # 2**b >= 256 sqrt(n*d)
    return 8 + ((n*d-1).bit_length()+1)//2


def probe(labels, keys):
    """Apply T and transpose T in two passes. All mask columns bit-packed."""
    order = slot_order(len(labels)//2)
    answers = []
    for slots in (order, order[::-1]):
        acc = defaultdict(int)
        out = [0]*len(labels)
        for i in slots:
            y = labels[i]
            out[i] = acc[y]
            acc[y] ^= keys[i]
        answers.append(out)
    return tuple(answers)


def chains(keys, before, after):
    """Use only the two answer vectors and the query. No original labels."""
    left = defaultdict(list)
    right = defaultdict(list)
    for i, (key, pre, post) in enumerate(zip(keys, before, after)):
        total = pre ^ post ^ key
        if pre not in (0, total):
            right[total, pre].append(i)
        end = pre ^ key
        if end not in (0, total):
            left[total, end].append(i)
    pred = {}
    for state, src in left.items():
        dst = right[state]
        if len(src) == len(dst) == 1:
            pred[dst[0]] = src[0]
    parts = [None]*len(keys)
    for j in slot_order(len(keys)//2):
        if j not in pred:
            parts[j] = j
        else:
            parts[j] = parts[pred[j]]
            assert parts[j] is not None
    return parts


def evaluate(prefix, parts):
    """Slow final step on the reconstructed classes. No access to true classes."""
    n = len(parts)//2
    cur = [{parts[2*i]} ^ {parts[2*i+1]} for i in range(n)]
    for layer in prefix[::-1]:
        cur = [cur[layer[2*i]] ^ cur[layer[2*i+1]] for i in range(n)]
    return [(len(row)//2) & 1 for row in cur]


def predict(graph, rng, width=None, stats=None):
    labels = graph[-1]
    d = len(graph)
    n = len(labels)//2
    assert d >= 2
    if width is None:
        width = bits(n, d)
    keys = [rng.getrandbits(width) for _ in labels]
    parts = chains(keys, *probe(labels, keys))
    if stats is not None:
        stats.update(bits=width, pieces=len(set(parts)))
    return evaluate(graph[:-1], parts)
