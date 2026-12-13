# How often the doubling rule can hold on a slow cyclic subset-sum list

For the exact list \(1,2,\ldots,2^{n-1}\) in \(C_p\), the binary sums fill the group at \(n=\lceil\log_2p\rceil\). We construct lists at the same width satisfying the same doubling rule on a fraction tending to one of the adjacent pairs and having only \(p^{o(1)}\) distinct binary sums. They also obey an exact multiplicative rule at a longer stride and exclude all collisions with a fixed-rank progression pattern at either end. This gives a limit on how many exceptional positions an argument using the doubling rule can tolerate.

Fix an integer \(r\ge1\). Call a normalized width-\(b\) head a progression pattern if its digits from the first disagreement agree, through those \(b\) sites, with the initial Taylor coefficients of
\[
       \pm\prod_{v=1}^s\sum_{j=0}^{m_v-1}(\epsilon_v T^{u_v})^j,
       \qquad 0\le s\le r,\quad m_v,u_v\ge1,\quad \epsilon_v=\pm1.
\]
The product need only agree on the inspected sites. Assume those sites belong to the list.

Take \(b=b(n)\to\infty\), \(b=o(n)\), and set \(\ell=\lfloor\log_2 b\rfloor\). For all sufficiently large \(n\), there exist positive distinct jumps \(a_0,\ldots,a_{n-1}\) in \(C_p\) with the following properties.

* The identity \(a_{i+1}=2a_i\) holds except on \(O(n/\ell+n/b)\) adjacent pairs. For a common integer \(D\le b^{O_r(1)}\) the identity \(a_{i+b}=Da_i\) holds at every available position.
* No signed collision, read from its first nonzero digit, has the indicated progression head of width \(b\). The same holds reading in reverse.
* The number \(Y\) of ordinary binary subset sums satisfies \(\ln Y=O_r((n/b+1)\ln b)\). For fixed \(r\) this order cannot be improved under the indicated pattern exclusion.

## A finite choice of weights

Split a block of \(b\) positions into consecutive groups of length \(\ell\), with a possibly shorter last group. In group \(j\) use integer weights \(c_i=h_j2^a\), where \(a\) is the local exponent starting at zero.

Consider all signed test vectors of length \(b\) obtained by prepending zero digits up to any initial position and taking a progression pattern from there through the end of the block. Include their reversals and the vectors \(e_i-e_j\) for \(i\ne j\). For reversed inspection from the last incomplete block, include the analogous reverse tests up to every possible right endpoint, with all uninspected sites zero. More explicitly one may include the forward and reversed tests on every subinterval, padded with zeros on its complement. Their number is at most \(b^{O_r(1)}\). Each stride \(u\ge b\) may be clipped to \(b\) and each length \(m>b\) to \(b\) in computing the first \(b\) coefficients. Discard tests with coefficients outside the signed alphabet. Every remaining test vector \(v\) is nonzero.

Choose a prime \(q\) exceeding twice the number of tests and \(2^\ell\), with \(q\le b^{O_r(1)}\) by Bertrand's postulate. Draw the \(h_j\) independently and uniformly modulo \(q\). The dot product \(\sum_i v_i c_i\) is a nonzero linear form in the \(h_j\) over \(\mathbb F_q\). In each active group its coefficient has absolute value between one and \(2^\ell-1\), since the highest occupied power of two exceeds all smaller powers combined. The probability of a zero is \(1/q\) for each test. Choose a simultaneous nonzero assignment for all dot products and take representatives \(1\le h_j\le q\). All \(c_i\) are positive and distinct.

## The list in a prime cycle

Put \(D=1+b\max_i c_i\) and \(a_{kb+i}=D^kc_i\), truncating at \(n\). A whole block of binary choices makes one base-\(D\) digit, strictly below \(D\). All endpoints are in \([0,D^{\lceil n/b\rceil})\), with upper endpoint smaller than \(p\) for large \(n\) by the stated assumptions. Thus an equality of endpoints entails equal binary sums on each aligned block separately. If a pair has the prescribed head starting at its first disagreement, its first active block has a nonzero dot product by construction. The same argument applies in reverse. The count and both multiplication rules follow from the construction. Distinct blocks use disjoint ranges of positive integer jump sizes.

For the matching lower order, take \(h=\lfloor b/\ln b\rfloor\). In each successive word segment of length \(h+b\) choose an arbitrary run of between zero and \(h\) ones starting at its first site, then use zeros. Two such words differ first by one constant-sign run followed by zeros through the next \(b\) inspected sites counting from that disagreement. This is a rank-one pattern. Their sums are distinct by the exclusion assumption. Hence \(Y\ge(h+1)^{\lfloor n/(h+b)\rfloor}\).

The multiplier two can also have large order in these examples. For any fixed \(0<\kappa<1/2\), at all but a vanishing fraction of primes in \((2^{n-1},2^n)\), both \(2\) and \(D\) have order greater than \(2^{\kappa n}\). Indeed a prime of smaller or equal order must divide \(\prod_{j\le2^{\kappa n}}(g^j-1)\) for one of \(g=2,D\). The logarithm of this integer is \(O(2^{2\kappa n}\ln g)\), and each prime costs at least \((n-1)\ln2\). The choice of weights and \(D\) is common to every prime of that width. The construction uses resets between groups. Exponential growth of the uninterrupted sequence \(1,x,\ldots,x^{n-1}\) for general eligible \(x\) remains the required estimate.
