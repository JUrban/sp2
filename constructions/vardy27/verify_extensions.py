"""Check the endpoints and matching grids for the other puncture dimensions."""

from verify import stocks, verify_matching_construction, verify_three_coordinate_projections


def verify_endpoints():
    # One normal axis, t <= 4/5, then 4/5 <= t <= 22/25.
    assert 32 * 4**25 < 5**25
    assert 16 * 22**26 < 19 * 25**25
    # One normal axis, 22/25 <= t <= 1.
    assert 22**26 < 25**25
    # Two normal axes, low and high ranges meeting at t=23/25.
    assert 64 * 23**25 < 9 * 25**25
    assert 9**2 * 25**25 > 23**27
    # Three normal axes, low and high ranges meeting at t=23/25.
    assert 2 * 23**25 < 25**25
    assert 17 * 25**6 > 23**7


if __name__ == "__main__":
    first, second = stocks()
    for stock in (first, second):
        verify_three_coordinate_projections(stock)
    for punctures in (1, 2, 3):
        for normal_dimension in range(1, punctures+1):
            verify_matching_construction(first, second, punctures, normal_dimension)
    verify_endpoints()
