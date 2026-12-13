# Verify the stronger endpoint on the regenerated and C++-verified witness.
J=16777216
U=50000000
with open("witness.hex") as f:
    P,Q,R,S=(int(f.readline(),16) for _ in range(4))
    assert f.read()==""
Q=min(Q,S)
e=7451*J//2500
assert Q.bit_length()==50001981
assert 3*Q < (1<<e)
assert (3*Q).bit_length()==50001982
assert e==50002814
print("Exact finite exponent 7451/2500: 3Q bit length=50001982, e=50002814, surplus=832 PASS")
