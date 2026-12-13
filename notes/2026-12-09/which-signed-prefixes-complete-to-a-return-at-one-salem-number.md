# Which signed prefixes complete to a return at one Salem number?

Let \(1<\beta<\sqrt2\) be a Salem number. Write \(\eta=\beta^{-1}\), \(H=\ln\beta\), \(O=\mathbb Z[\beta]\), and let \(v'\) denote the conjugate of \(v\in O\) under \(\beta\mapsto\eta\). Then

\[
 \left\{\sum_{i=0}^{N-1}d_i\beta^i:
       N\ge0,\ d_i\in\{-1,0,1\}\right\}
   =\{v\in O: |v'|<(1-\eta)^{-1}\}.                       \tag{1}
\]

In particular let \(U\ne0\) be any signed polynomial of degree less than \(b\). There is a finite signed multiple of the minimal polynomial of \(\beta\) whose original \(b\) digits are exactly those of \(U\), including every specified zero, if and only if

\[
                  |U(\eta)|<\frac{\eta^b}{1-\eta}.           \tag{2}
\]

The width of the completing word may depend on \(\beta,b,U\).

## A central interval in the contracting coordinate

In the Minkowski space of \(O\), use the two real embeddings and the remaining complex embeddings, one per conjugate pair. There are positive constants \(C,a,c\) depending on \(\beta\) such that all order points in the following box are represented by binary digits on \([-m,m]\) for all sufficiently large \(m\):
\[
 |r-C\beta^{m+1}|,\ |r'-C\beta^{m+1}|\le a\beta^{m+1},
 \qquad \|\mathbf v\|\le c m .
\]
This is the native box assertion in the proof of the binary covering theorem, at its display (5). [Native binary window and its real mesh](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md)

Fix \(c_0=a\beta/2\) and consider \(v\in O\) with \(|v'|<c_0\). Put \(w=\beta^{-m}v\in O\). In the expanding coordinate \(w\) tends to zero. Its contracting coordinate is \(\beta^m v'\), and its other coordinates have bounded norm because the corresponding embeddings of \(\beta\) have modulus one. The intersection of the box and its translate by \(-w\) thus contains a Euclidean ball whose radius tends to infinity. The full order lattice has finite covering radius, so some \(v_0\in O\) and \(v_0+w\) both lie in the box. Subtract their binary representations and multiply by \(\beta^m\). This gives a signed representation of \(v\) on \([0,2m]\).

## Reaching the whole open interval

Fix \(|v'|<1/(1-\eta)=\beta/(\beta-1)\). Choose \(a_0\) strictly between \(|v'|/\beta\) and \(1/(\beta-1)\). The real mesh in the cited binary window approximates every point in \([-a_0\beta^k,a_0\beta^k]\) to any fixed positive absolute accuracy by signed sums \(\sum_{i<k}e_i\beta^i\), for all sufficiently large \(k\). Apply it to \(\beta^{k-1}v'\) with error \(<c_0/\beta\). Reversing the digits gives \(D(T)=\sum_{i<k}e_iT^{k-1-i}\) and
\[
              |\eta^{-k}(v'-D(\eta))|<c_0 .
\]
The order element \((v-D(\beta))/\beta^k\) now has a signed representation on nonnegative sites by the central-interval result. Shifting it up by \(k\) leaves the \(k\) digits of \(D\) free for the chosen prefix. Every finite signed representation satisfies the strict upper bound in (1) by the geometric series. This proves both directions, and applying (1) to \(-\beta^{-b}U(\beta)\) gives (2).

For a fixed nonzero \(U(\eta)\), the longest permissible prescribed width, if at least \(\deg U+1\), is precisely \(\lceil H^{-1}\ln(1/((1-\eta)|U(\eta)|))\rceil-1\). If \(U(\eta)=0\), every larger width is permissible by zero padding. For example take
\[
                   U_r(T)=\prod_{i=0}^{r-1}(1-T^{2^i}).
\]
Its supports in the expansion are all distinct, with signs in \(\{-1,1\}\). For fixed \(r\) as \(H\downarrow0\), the maximum width equals
\[
   \frac{(r+1)\ln(1/H)-\binom r2\ln2}{H}+O_r(1).
\]
Thus the leading coefficient in the opposite-sign obstruction for rank-\(r\) progression heads is attained at every such Salem source, whenever \(H\) is sufficiently small for the width to contain this fixed head. [First opposite-sign and progression-head bounds](how-far-the-first-opposite-sign-can-lie-in-a-salem-return.md)

## Simple first returns with both ends prescribed at every large width

Prescribe two nonempty signed strings, to be read inward from the left and the right with their given signs. Suppose each starts with a nonzero digit, satisfies (2), and has a nonzero value at \(\beta\) for every nonempty prefix, including its whole prescribed string. For every sufficiently large width there exists one signed word realizing both exact strings, with no proper nonempty zero prefix and with a simple root at \(\beta\). These conditions on each head are also necessary for arbitrarily long first returns. The condition at the high end uses reciprocity of the minimal polynomial. The lower bound on the width can depend on the source and both strings.

A completion of either head can be cut at its first zero partial value to obtain a first return with the head strictly before its terminal site. Reverse the second first return to get the desired terminal string. Reversal preserves first returns since \(\beta^{-1}\) is a conjugate of \(\beta\), and a zero prefix of a return is equivalent to a zero complementary suffix. For the proof one may change the common sign to normalize the first low digit to \(+1\). Normalize each piece to constant \(1\), recording the required sign of the final piece. For first returns \(A,B\) with constant \(1\), write \(\varepsilon_A\) for the leading sign of \(A\). The splice
\[
              A*B=A-\varepsilon_A T^{\deg A}B
\]
is a signed first return of degree \(\deg A+\deg B\) and leading sign \(-\varepsilon_A\varepsilon_B\). Before the shared site, partial sums are those of \(A\); from the shared site onward they are the scaled nonempty partial sums of \(B\).

There is a first return \(F\) at \(\beta\), of degree \(l\ge2\), with zero neighboring digits at sites \(1\) and \(l-1\). Indeed \(\beta^2\) has Mahler measure at most \(\beta^2<2\). A width \(N\) binary list at this fixed unit has at most \(O_\beta(N^d(\beta^2)^N)\) endpoints by conjugate boxes and norm separation, so some two binary tapes coincide. Take a nontrivial first excursion of their difference at \(\beta^2\), substitute \(T^2\), and choose the sign for constant \(1\). The two words
\[
                   G_\pm=(1\pm T^{l-1})F
\]
are first returns of equal degree \(2l-1\), with opposite leading signs. In their two-site overlap the only new proper cut is at \(l-1\); its value is \(\beta^{l-1}(\pm1-\varepsilon_F\beta)\ne0\). The zero neighboring digits ensure all coefficients are signed. Traversing a preceding piece and then \(G_+\) or \(G_-\) by one-site splices gives both choices of sign for the next piece at the same width.

We also need two interchangeable pieces of the same degree and leading sign but different derivatives at \(\beta\). There is some simple first return \(B\) at \(\beta\). Indeed the native fair collision probability at width \(N\) is at least \(\exp[-NH-O_\beta(\ln(2N))]\), whereas coincidence modulo the square of the minimal polynomial costs at most \(\exp[-NI(2H)]\), where \(I(2H)>H\) since \(H<\ln\sqrt2\). A simple signed difference has at least one simple excursion by the product rule. [Repeated-factor atom estimate and the simple first-return argument](how-few-binary-sites-an-endpoint-preserving-edit-needs-to-change-the-derivative.md)

Write \(d_A=A'(\beta)\). The derivative splice rule is \(d_{A*B}=d_A-\varepsilon_A\beta^{\deg A}d_B\). If \(d_F=0\), the pieces \(F*B\) and \(B*F\) have derivatives differing by \(-(1+\varepsilon_F\beta^l)d_B\ne0\). If \(d_F\ne0\), take \(F*G_+\) and \(G_+*F\). Their derivatives differ by
\[
                   -\beta^{l-1}(1+\varepsilon_F\beta)d_F\ne0 .
\]
In both cases their degrees and leading signs agree.

Start from the low-head first return and end with the high-head first return, using one-site splices only. Between them insert any prescribed order of the following pieces: a number of copies of \(F\) and \(G_+\) to adjust the degree, one of the interchangeable derivative pieces, and one of \(G_\pm\) to adjust the terminal sign. The first splice occurs after the low head. The terminal string avoids the final shared site because its reversed completion strictly extends it. The increments \(l,2l-1\) are coprime, so all sufficiently large total degrees are realizable. The equal-degree sign alternatives realize the exact sign at the high end. At fixed terminal sign, the two derivative alternatives have the same leading sign, hence all subsequent splice signs coincide. Their nonzero derivative difference is multiplied only by a signed power of \(\beta\). At least one complete word has a simple root, as asserted.

For a fixed source and fixed heads these same conclusions hold at width \(n=\lceil\log_2p\rceil\) for every sufficiently large prime \(p\) admitting a reduction. Every nonvanishing prefix and the nonzero derivative have nonzero integer norm bounded by \(O_\beta(n^{2d}\beta^n)\), by evaluation in the two real and \(d-2\) unit-circle embeddings. This is less than \(p\) for large \(p\). Thus no proper zero or derivative cancellation is introduced at any reducing root.

## The number of further digits required

Suppose a signed width-\(b\) head \(U\) satisfies (2). Write \(L\ge0\) for the smallest possible added width, and let
\[
                 M_U=\max_{\substack{\zeta\sim\beta\\|\zeta|=1}}|U(\zeta)| .
\]
Here \(\zeta\sim\beta\) ranges over conjugates. For a fixed \(\beta\), uniformly over every head and width,
\[
                1+M_U\ \le\ 1+L\ \le\ C_\beta(1+M_U).          \tag{3}
\]
In particular only \(O_\beta(1+\#\operatorname{supp}U)\) more sites are needed, regardless of the largest exponent in the head. The lower bound follows by evaluating the added signed tail at each \(\zeta\).

For the upper bound put \(v=-\beta^{-b}U(\beta)\) and \(R=1/(1-\eta)\). Its expanding coordinate is bounded by \(1/(\beta-1)\), and its neutral coordinates have moduli at most \(M_U\). Choose \(\sigma\in\{-1,1\}\) with \(\sigma v'=|v'|\). The order element \(1-\sigma(1-\beta)v\) has a strictly positive conjugate \(1-|v'|/R\). Its nonzero integral norm has modulus at least one. The opposite real factor is at most two in modulus, and each neutral factor at most \(1+2M_U\). Consequently
\[
                 1-|v'|/R\ \ge\ [2(1+2M_U)^{d-2}]^{-1}.        \tag{4}
\]

While the absolute contracting coordinate \(x\) is above \(R/2\), remove the digit of its sign and divide the residual by \(\beta\). The new magnitude is \((x-1)/\eta\ge0\) since \(R/2>1\). Its distance from \(R\) is exactly \((R-x)/\eta\). This settles the overshoot at the last such step and, by (4), reaches \([0,R/2]\) in \(O_\beta(\ln(2+M_U))\) steps. On that central half of the full interval the real mesh used in (1) needs only one fixed width depending on \(\beta\), since one may fix \(a_0\) between \(R/(2\beta)\) and \(1/(\beta-1)\). It brings the contracting coordinate into \((-c_0,c_0)\).

The resulting order element has expanding coordinate of modulus at most \(2/(\beta-1)\), since all digits removed formed one initial word. Each neutral coordinate has modulus at most \(M_U+O_\beta(\ln(2+M_U))\). In the central-box argument choose \(m=\lceil C'_\beta(1+M_U)\rceil\). For sufficiently large \(C'_\beta\), the overlap contains a ball of radius greater than the fixed lattice covering radius. Indeed the shifted neutral vector consumes at most half the neutral radius \(cm\), and in both real coordinates the overlap radii are \(\gg_\beta\beta^m\). This gives a signed word on \([0,2m]\) after the already removed initial digits. It proves (3).

If all nonempty native prefixes are nonzero, shortest completion is already a first return. For two such admissible heads of widths \(b_1,b_2\) with neutral maxima \(M_1,M_2\), the two-ended simple first returns with exact signs above exist at **every** width
\[
                     n\ge b_1+b_2+C''_\beta(1+M_1+M_2).
\]
Indeed the two shortest first returns have widths at most \(b_i+O_\beta(1+M_i)\). All orientation and derivative pieces and the conductor of the semigroup generated by \(l,2l-1\) depend only on \(\beta\). The same uniform norm bound transfers these conclusions at each sufficiently large reducing prime when \(n=\lceil\log_2p\rceil\), even for heads varying with \(p\).
