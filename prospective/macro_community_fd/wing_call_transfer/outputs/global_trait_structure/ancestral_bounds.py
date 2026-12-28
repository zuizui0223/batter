"""Counts across all minimum-change reconstructions on a pruned tree."""
import numpy as np


def state_bounds(root, translation, tip_labels):
    states = ["open","edge","narrow"]
    # Per possible root state: cost and lower/upper counts for the two transitions.
    def visit(node):
        if node.is_terminal():
            state = tip_labels.get(translation[node.name])
            if state is None:
                return None
            cost = np.full(3, np.inf)
            cost[states.index(state)] = 0
            return cost, np.zeros((3,2)), np.zeros((3,2))
        children = [result for child in node.clades if (result := visit(child)) is not None]
        if not children:
            return None
        if len(children)==1:
            return children[0]
        cost = np.zeros(3)
        low = np.zeros((3,2))
        high = np.zeros((3,2))
        for subcost, sublow, subhigh in children:
            for i,parent in enumerate(states):
                score = subcost + (np.arange(3)!=i)
                best = score==score.min()
                counts = np.array([[{parent,child}=={"open","narrow"},child=="open" and parent!="open"] for child in states])
                cost[i] += score.min()
                low[i] += (sublow+counts)[best].min(axis=0)
                high[i] += (subhigh+counts)[best].max(axis=0)
        return cost,low,high
    cost, low, high = visit(root)
    best = cost==cost.min()
    return [int(cost.min()),*low[best].min(axis=0).astype(int),*high[best].max(axis=0).astype(int)]
