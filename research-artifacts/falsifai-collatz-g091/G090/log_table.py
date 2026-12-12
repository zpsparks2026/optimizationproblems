# Exact integer upper/lower fixed-point mantissa logs: no floating point.
# log2(x) in [floor(log2(x**4096))/4096, (floor(...)+1)/4096].
# x ranges over 4096..8192. 4096=2**12.
for x in range(4096,8193):
 print(pow(x,4096).bit_length()-1-12*4096)
