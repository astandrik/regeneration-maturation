"""Data-free tests for the two-stream solution and information model."""
from two_check import enumerate_small,boundary
from adversary import halfopen_cases,control_game
from hidden_check import test_hidden

if __name__=='__main__':
    assert __debug__
    enumerate_small()
    boundary()
    print('PASS rational interior comparisons',halfopen_cases())
    print('PASS exhaustive query games',control_game())
    print('PASS hidden-stage subsets',test_hidden())
