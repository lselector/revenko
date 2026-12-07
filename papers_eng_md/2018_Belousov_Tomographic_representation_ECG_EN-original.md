<!-- Converted from papers_eng/2018_Belousov_Tomographic_representation_ECG_EN-original.pdf with pymupdf4llm (text layer, no OCR). Figures are not included; see the PDF. Operator hats lost in the PDF text layer are shown as ^. -->

# **TOMOGRAPHIC REPRESENTATION OF ELECTROCARDIOGRAM SIGNALS** 

**Yu. M. Belousov,**[1] _[∗]_ **N. N. Elkin,**[2] **V. I. Man’ko,**[3] **E. G. Popov,**[4] **and S. V. Revenko**[4] 

> 1 _Moscow Institute of Physics and Technology (State University) Institutskii per. 9, Dolgoprudny, Moscow Region 141700, Russia_ 

> 2 _State Research Center of the Russian Federation “Troitsk Institute for Innovation and Fusion Research” Troitsk, Moscow 142190, Russia_ 

> 3 _Lebedev Physical Institute, Russian Academy of Sciences Leninskii Prospect 53, Moscow 119991, Russia_ 

> 4 _National Medical Research Center of Cardiology Ministry of Health Care of the Russian Federation Cherepkovskaya Street 15A, Moscow 121552, Russia_ 

> _∗_ Corresponding author e-mail: theorphys @ phystech.edu 

## **Abstract** 

We consider signals of an arbitrary nature in the tomographic representation and compare their tomographic representation and the fractional Fourier transform. Also we illustrate how to apply the tomograms and the identical Radon transform for processing medical electrocardiogram (ECG) signals. The first results obtained show that, in contrast to routine Fourier analysis, the Radon transform revealed additional information for patients with early signs of ischemic heart disease (IHD) compared to healthy persons. 

**Keywords:** tomography, signal analysis, medical signal, Wigner–Ville function. 

## **1. Introduction** 

In quantum mechanics, the system pure states are described by complex wave functions depending on the particle position [1,2]. In classical physics, the evolution of the particle state, as well as any system state, is described by a function of time or some signal, e.g., electric signal associated with activity of the human heart and reflecting properties of its state. Analysis of quantum system states, i.e., the study of wave function properties in quantum physics or analysis of signal functions of time in classical processes, use similar mathematical methods; Fourier analysis [3] and wavelet analysis [4] are examples of such general methods. In quantum mechanics, the different kinds of transforms of wave functions or density matrices [5, 6] describing the states of systems with thermal fluctuations are used to clarify better the relations of classical and quantum properties of the systems. 

For example, Wigner introduced [7] the Wigner function of position and momentum of the quantum particle analogous to the probability density of classical particle in its phase space. Some other different versions of such phase-space functions, called quasidistributions, were introduced in quantum mechanics, 

e.g., the Husimi–Kano function [8,9] and the Glauber–Sudarshan function [10,11], which are widely used to describe the properties of laser electromagnetic fields. In view of the Fourier transform of functions of time, the classical signal can be associated with functions of frequency. 

In quantum mechanics, the Fourier transform of the wave function, being dependent on the particle’s position, determines the wave function in the momentum representation, and this wave function depends on the momentum. The Wigner function depends on both variables, namely, on the position and momentum. 

In classical signal analysis, there exists an analogous function, depending on time and frequency, introduced by Ville [12]; it has the properties of quasidistributions determined in the time–frequency plane. 

All the discussed functions are related to one another by means of different integral transforms; the sets of such transforms were studied, for example, in [13, 14], as well as in [15]. One of the integral transforms is the Radon transform [16]. It was shown in [17] that the Radon transform of the Wigner– Ville function yields the probability density called quantum tomogram, and this tomogram determines the Wigner–Ville function. 

At present, spectacular progress is achieved in the development of the probabilistic approach to the basic principles of quantum mechanics; see, for instance, [18]. This approach is based on the tomographic representation of the density matrix and the Wigner function yielded by the Radon transform. The probabilistic approach made it possible to apply the methods of quantum mechanics to the description of various signals; the most comprehensive description of this method is given in [19]. 

In the last decade, the use of the tomographic representation is widely employed to reduce noise in severely degraded signals [20–22]. Of special interest are the attempts to use the tomographic approach to transform and analyze medical signals [23, 24]. Processing of such signals widely uses the Fourier transform, which is now a routine tool in the interpretation of electrocardiograms (ECG); see, for example, [25,26]). 

The mathematical apparatus of quantum mechanics operates with vectors in Hilbert space or complex wave functions. In contrast, the medical signals are variable physical quantities described by the real functions. Therefore, Sec. 2 of this paper closes the gap between the concepts of quantum mechanics and the real physical signals, such as ECG. In Sec. 3, we explain the mathematics used in tomography, and in Sec. 4 we apply it to analyze two typical ECGs recorded from a healthy examinee and a patient with early signs of ischemic heart disease (IHD). 

It is reasonable to recall that early diagnostics of cardiovascular diseases is an urgent medical and social problem, which became increasingly important in relation to unfavorable changes in modern lifestyle manifested by a dramatic decrease of physical load and exercises, unbalanced diet, and augmented stress originating from the modern multimedia environment. It is common knowledge that numerous severe pathologies (cardiovascular included) can be treated at the initial stage provided the correct diagnosis was established using early diagnostic methods. The problems of such diagnostics relate to the similarity between the parameters of the patients with an early developing pathology and those of a healthy person. This study was designed to assess the novel vistas opened by analysis of human ECG with its tomographic representation. 

## **2. Signal Analysis** 

Normal signal of any nature (e.g., electromagnetic, acoustic, seismic, signals from the financial markets, and so on) is a physical value, which is set by a real time-dependent function _f_ ( _t_ ) = _f[∗]_ ( _t_ ) as usual. Different integral transforms are used while a signal is processed. Among them, the Fourier and wavelet linear transforms are the more developed. We obtain a signal representation on a frequency axis if the Fourier transform of the signal is performed. In this case, the examined signal will be represented as a complex function of frequency _f_ ( _ω_ ) in a general situation. In other words, we can represent the same physical value but in different system frames, i.e., in different representations. 

From this point of view, there is a complete analogy with the quantum system state _ψ_ description in different representations. We know that any quantum system state is given by the Dirac vector _|ψ⟩_ in the Hilbert space, which is determined by the wave function _ψ_ ( _x_ ) = _⟨x|ψ⟩_ in the coordinate space (see, e.g., the review [27]). In the momentum space, this state is given as a function of momentum _ψ_ ( _p_ ) _≡ ψp_ = _⟨p|ψ⟩_ . 

Now we consider signals that are given by vectors in the Hilbert space _|f ⟩_ , and the dependence on time of this signal is nothing else but its temporal representation, i.e., 

**==> picture [278 x 12] intentionally omitted <==**

The relation (1) is valid when a set of vectors _|t⟩_ is the basis. So, to continue this analogy, we need to introduce a _Hermitian_ operator of time _t_[ˆ] , which is analogous to the space coordinate operator _q_ ˆ in quantum mechanics. _[∗]_ This means that we are introducing a formalism of signal vector states _|f ⟩_ in the _t_ -representation, 

**==> picture [280 x 13] intentionally omitted <==**

where _t_ is the current time. 

We can introduce a _Hermitian_ operator of frequency _ω_ ^ since we consider both temporal and frequency representations of the signal. In correspondence with the Fourier transform, it acts on the signal function in the time representation as follows: 

**==> picture [290 x 24] intentionally omitted <==**

The time and frequency operators introduced by this way satisfy the commutation relation [ _t,_[ˆ] ^ _ω_ ] = i _._ This relation can be considered as an analog of the commutation relation for operators of coordinates and momenta of quantum systems. So, with regard to the operators _t_[ˆ] and _ω_ ^, the variables are canonically conjugate. 

The so-called _analytical signal fa_ ( _t_ ) = _⟨t|fa⟩_ is put in line with a real signal _f_ ( _t_ ) in accordance with the following rule. Let us consider the Fourier transform of a real function _[†]_ 

**==> picture [355 x 25] intentionally omitted <==**

We can interpret a spectral decomposition as “the frequency representation” of a signal _|f ⟩_ . We have identified, however, _a transition matrix_ , which is an analog of the de Broglie wave, 

**==> picture [289 x 26] intentionally omitted <==**

> _∗_ In other words, we consider the signal description in “ _t_ -representation.” 

> _†_ Everywhere further, an integral written without limits is understood as a definite integral in infinite limits _−∞ < t < ∞_ . 

A complex analytical signal _fa_ ( _t_ ) is determined by “the wave function” in the frequency representation as follows: 

**==> picture [295 x 11] intentionally omitted <==**

with the Heaviside function 

**==> picture [344 x 34] intentionally omitted <==**

So, Fourier components for _ω >_ 0 of the Fourier decomposition of an analytical signal _fa_ ( _t_ ) coincide with Fourier components of a real signal _f_ ( _t_ ). For negative frequencies _ω <_ 0, they are equal to zero. “The wave function” of an analytical signal _|fa⟩_ in the time representation reads 

**==> picture [403 x 38] intentionally omitted <==**

In other words, we have 

**==> picture [329 x 38] intentionally omitted <==**

Now we use the well-known relation for generalized functions 

**==> picture [331 x 38] intentionally omitted <==**

where the symbol _℘_ indicates the main value. So, the application of _℘t[−]_[1] to the integral of any function Φ( _t_ ) is understood as 

**==> picture [234 x 40] intentionally omitted <==**

Application of the property (10) to a definition of the analytical signal (9) shows that _fa_ ( _t_ ) has an imaginary part. So, it is connected with a real signal by the following relation: 

**==> picture [328 x 38] intentionally omitted <==**

We can find an analytical signal _fa_ ( _t_ ) if the real signal _f_ ( _t_ ) is known and backwards, 

**==> picture [297 x 12] intentionally omitted <==**

where _fa[∗]_[(] _[t]_[)][is][a][complex][conjugate][function.] 

Note that both real and imaginary parts of an analytical signal are connected with each other by a “dispersion relation,” which is identical to the well-known dispersion relation for susceptibilities in statistical physics and macroscopic electrodynamics. 

We can change the order of integration in the analytical signal definition (9). In fact, let us use the definition (9) in Eq. (12), taking into account that the signal function _f_ ( _t_ ) is real, 

**==> picture [427 x 103] intentionally omitted <==**

Thus, we obtain 

Equation (13) shows that both integrals of an analytical signal with generalized function _δ−_ ( _t − t[′]_ ) and with “complete” _δ_ -function coincide. 

## **3. Density Matrix, Wigner Function, and the Signal Tomogram** 

The approach to signal analysis given in the previous section allows us to continue analogies with the description of quantum systems. Namely, we apply the tomographic representation for the signal description. Thus, one can assume that the totality of all signal values is represented by a set of vectors _|f ⟩_ in the space of all possible values; the symbol _f_ designates a signal amplitude in this case. In general, this value can be a complex one. The space of states must be complete, i.e., 

**==> picture [351 x 25] intentionally omitted <==**

This assumes that the signal amplitude can take continuous values in some interval [ _f_ min _, f_ max]. In other words, it has a continuous spectrum. A signal takes a discrete values if it is represented in a digital form. In this case, properties (14) must be rewritten as follows: 

**==> picture [340 x 36] intentionally omitted <==**

Let us introduce the signal density matrix, in view of quantum mechanics methods. It will be determined as the density matrix of the pure state, 

**==> picture [276 x 11] intentionally omitted <==**

This relation in the “time representation” reads 

**==> picture [328 x 12] intentionally omitted <==**

Now we define the signal’s Wigner–Ville function as follows [12]: 

**==> picture [348 x 39] intentionally omitted <==**

The reverse transform is determined in complete correspondence with the Wigner function of the quantum system; it is 

**==> picture [347 x 39] intentionally omitted <==**

A signal can be expressed through the Wigner function using Eq. (17) for _t[′]_ = 0, 

**==> picture [334 x 39] intentionally omitted <==**

The signal value at the initial time in any case can be represented as 

**==> picture [101 x 15] intentionally omitted <==**

where the phase _ϕ_ (0) at the initial time remains undetermined. Accordingly, we have 

**==> picture [342 x 90] intentionally omitted <==**

Now we are in the position to determine the signal tomogram [28], 

**==> picture [373 x 37] intentionally omitted <==**

where _X_ is the eigenvalue of the Hermitian operator 

**==> picture [148 x 14] intentionally omitted <==**

One takes as usual 

**==> picture [348 x 11] intentionally omitted <==**

The eigenvalue of _X_[^] is located at the straight line of the first quadrant in the plane of variables ( _t, ω_ ). The Wigner function can be written explicitly through a signal function after substituting Eq. (22) into the definition (18); we arrive at 

**==> picture [425 x 26] intentionally omitted <==**

One can integrate Eq. (24) over the _ω_ variable 

**==> picture [329 x 38] intentionally omitted <==**

Thus, we have 

**==> picture [423 x 25] intentionally omitted <==**

Performing the integration over _u_ , we obtain 

**==> picture [405 x 26] intentionally omitted <==**

Let us change variables in the integral (27) as follows: 

**==> picture [317 x 12] intentionally omitted <==**

The Jacobian of the transform (28) is equal to _−_ 1, but the integration limits extend from _−∞_ to + _∞_ , and we obtain 

**==> picture [433 x 72] intentionally omitted <==**

Finally, we rewrite the tomogram definition introducing the more “usual” notation of the integration variable by letter _t_ as follows: 

**==> picture [373 x 42] intentionally omitted <==**

The obtained tomographic representation is strictly connected with the so-called fractional Fourier transform (FRFT); see, e.g., [29], which is widely used, say, in quantum optics. 

On the other hand, it is the same as the Radon transform [30]. An usual FRFT is written in the form 

**==> picture [412 x 38] intentionally omitted <==**

The dimensionless variable _α_ changes in the interval 0 _≤ α ≤_ 1 and is called the transformation order. The transformation order is connected with the previously introduced parameters by the relation _α_ = 2 _θ/π_ . In this case, relation (23) can be rewritten as follows: 

**==> picture [318 x 21] intentionally omitted <==**

It is easy to see that the tomographic representation is equal to the squared of FRFT modulus 

**==> picture [307 x 13] intentionally omitted <==**

## **4. Tomogram Calculation** 

If the identical transform is realized at _α_ = 0 and at _α_ = 1, we obtain the Fourier transform. Numerical calculation on a computer of this kind of transform is complicated due to two reasons. First, the real signal (cardiogram) has a complex fine-scale structure and demands a large number of a grid nodes in a numerical representation. Second, the integral transform core is an imaginary exponent of a quadratic function. So, it is a frequently oscillating function and provides additional problems in the approximation of the integral by quadrature formulas. The best way to overcome these difficulties is in a reduction of FRFT to the integral of the convolution type; see, e.g., [31]. The following application of the fast Fourier transform algorithm makes the procedure more successful. Using the identity _μX_[2] _−_ 2 _Xt_ + _μt_[2] = ( _μ −_ 1) _X_[2] + ( _X − t_ )[2] + ( _μ −_ 1) _t_[2] [31], one can transform Eq. (31) to the following form: 

**==> picture [408 x 38] intentionally omitted <==**

where 

**==> picture [118 x 27] intentionally omitted <==**

Integral in Eq. (34) has a type of convolution. 

The interval 0 _≤ α ≤_ 1 was broken into 50 equal distances, and the parameter _α_ takes 51 values, including the boundaries of the interval. The quadrature formula for integral (34) was constructed on a uniform grid. The grid size was determined automatically for the given precision of calculations. The permissible relative error of calculations was taken to be of the order of 10 _[−]_[5] . This precision was achieved with a grid size up to 2[24] nodes. One tomogram calculation on a PC was executed from a few to tens of minutes of computer time due to the FFT algorithm application. 

It should be noted that the tomogram form essentially depends on the choice of the unit of time representation. In primary data received from a device, time _T_ is given in seconds, as usual. When a tomogram is calculated, a dimensionless time _t_ = _T/T_ 0 is used, where _T_ 0 is the unit of time in seconds. The frequency scale in the tomogram cross-section at _α_ = 1 is determined unambiguously by a choice of _T_ 0. Namely, the value _ω_ = _T_ 0 _[−]_[1] _[X]_[is][the][circular][frequency,][and][it][has][the][dimension][of][rad/s.] 

## **5. Tomograms for ECG Signal** 

The results obtained were applied for processing human electrocardiogram signals (ECG). For these reasons, two ECGs with high resolution were taken from the database of the medical center “Practical Neurology,” Moscow. One of them was recorded from a healthy man aged 27 years, and the second from a patient (aged 70 years) with early ischemic heart disease (IHD) manifested by mild chest pain during physical exercises. 

The ECGs were read with the patient in supine position under normal breathing with an original electrocardiography amplifier characterized by an input short-circuit noise of 3,600 and 900 nV[2] /Hz in the frequency bands of 0.1 – 0.2 and 1.0 – 2.0 Hz, respectively. The resolution was further enhanced by a 100-fold decimation of the primary digital signal, which reduced the sampling rate to 160 Hz and decreased the input noise of the instrumentation system by 10 times [25]. 

**==> picture [486 x 185] intentionally omitted <==**

**----- Start of picture text -----**<br>
a) b)<br>**----- End of picture text -----**<br>


**Fig. 1.** Analyzed ECG segments of a healthy man (a) and a patient with initial symptoms of IHD (b). Here, the ordinate in _μ_ V, the time unit _T_ 0 = 1 s. 

A differential ECG signal was read with two chest electrodes _V_ 1 and _V_ 2 made of Ag/AgCl. The resulting signal was equal to the difference ( _V_ 1 _− V_ 2). The reference electrode was mounted on the right leg. This recording mode with a short inter-electrode distance ( _∼_ 10 cm) diminished oscillations of the isoline resulting from the mechanical effect of respiration excursions. 

Figure 1 shows both analyzed ECGs. It clearly demonstrates the unobviousness of direct “visual” assessment of the cardiac state by the ECG shape at the initial stages of cardiac pathology. Indeed, the evident ‘’instability” of ECG amplitude (Fig. 1 a) reflects its normal variations during the respiratory cycle, including those related to neural cardiotropic influences. In contrast, the more stable form of ECG in IHD patients (Fig. 1 b) can result from pathological alterations in the heart manifested by abnormal (enhanced) automaticity [32]. 

We limited the analysis of ECG to a segment length of 40 s, which included _∼_ 40 cardiac cycles. This _∼_ length encompassed the slow oscillations of ECG at the frequencies related to Mayer waves ( 0.1 Hz) [33] and respiration (0.2 – 0.5 Hz). 

It should be noted that a tomogram can take nonnegative values only, and, because of this, the square of the signal modulus is given in the figures. The signal tomogram allows us to track the continuous transition from a temporary representation to its Fourier spectrum. Since the tomogram is a function of two variables, it can be represented by a 3D plot. This graph contains a large amount of information, and it is very complicated for analysis in a general case. So, examination of the cross-section at different values of the transformation order ( _α_ angle) is more suitable. Nevertheless, the complete tomograms of the signals are shown in Fig. 2 to illustrate the total picture. The tomogram shows that the Fourier spectrum is symmetrical because the frequency varies in infinite limits _−∞ < ω < ∞_ in representation (22). 

Visual analysis of the three-dimensional pictures shows a very clear relief pattern with a large number of peaks; importantly, the number of peaks in a healthy patient is smaller than the corresponding number in the patient with IHD. One can see that the maximum of a mixture of two signal representations at the “angle” _α_ = 1 _/√_ 2 is achieved, and the tomogram is the least informative. The picture essentially changes when approaching _α →_ 1. The Fourier spectrum formation strongly depends on details of the initial time representation of the signal in this case. Note also that a significant influence on the processing results 

**==> picture [468 x 172] intentionally omitted <==**

**----- Start of picture text -----**<br>
a) b)<br>**----- End of picture text -----**<br>


**Fig. 2.** Tomogram of ECG signals shown in Fig. 1 for a healthy man (a) and for a patient with initial symptoms of IHD (b). 

**==> picture [486 x 180] intentionally omitted <==**

**----- Start of picture text -----**<br>
a) b)<br>**----- End of picture text -----**<br>


**Fig. 3.** Square of the Fourier transform modulus of ECG signal shown in Fig. 1 for a healthy man (a) and for a man with initial symptoms of IHD (b). 

**==> picture [486 x 179] intentionally omitted <==**

**----- Start of picture text -----**<br>
a) b)<br>**----- End of picture text -----**<br>


**Fig. 4.** Cross-section of ECG-signal tomogram shown in Fig. 1 for the transformation parameter _α_ = 0 _._ 96 for a healthy man (a) and for a man with initial symptoms of IHD (b). 

is the existence of a linear change of electrode potentials at the time interval under examination because of parasitic contributions to the Fourier spectrum. It is necessary to correct a linear “trend” if it exists before the beginning of a tomogram calculation. 

Visual inspection of 3D tomograms (Fig. 2) can select the value of _α_ , which corresponds to the most prominent differences between two 3D plots manifested by their peaks. Evidently, two plots are especially different at _α →_ 1. To show these differences most illustratively, the data were plotted as the Fourier spectrum of the signals under examination in Fig. 3, and the cross-section for _α_ = 0 _._ 96, in Fig. 4. Both figures show that the IHD patient had extra well-resolved peaks in comparison with that of a healthy person. 

This is an expected result because it reflects the abnormal (enhanced) automaticity of the heartbeats, which is characteristic of various heart diseases, IHD included [34]. 

Comparison of the Fourier spectrum in Fig. 3 and a cross-section of the tomogram in Fig. 4 shows that the latter reveals more differences between both examined ECG signals. Actually, while the ECG spectrum of the normal examinee obviously did not change after replacing the routine Fourier transform by the cross-section of the tomogram at _α_ = 0 _._ 96 except for widening of the spectral peaks, the spectrum of the IHD patient acquired the zero-frequency peak and the third harmonic. 

When inspecting the extra peaks in Fig. 4, one can see that the 3D plot in Fig. 2 also has the corresponding “hills,” which are somewhat shifted from the left back plane. Thus, a relatively small deviation from the classical Fourier transform to the cross-section of the tomogram results in pronounced differences in the ECG spectra obtained for the normal examinee and a patient with early IHD. 

The data obtained suggest that, in contrast to the routine Fourier spectrum of ECG (and more so in contrast to time-domain ECG), the tomogram with _α_ ≲ 1 makes it possible to detect early differences between normal and quasinormal cardiac activity. 

## **6. Conclusions** 

The present observations show the prospectiveness of ECG analysis with tomographic representation or the Radon transform in representative groups of healthy persons and patients with early signs of IHD. In contrast to routine Fourier analysis, the Radon transform revealed extra spectral peaks in the IHD patient. Hopefully, this finding may lead to the development of an effective method to reveal early cardiac abnormalities based on the Radon transform. 

## **Acknowledgments** 

This research was partially supported by the Government of the Russian Federation under Agreement No. 05.Y09.21.0018 and the Ministry of Education and Science of the Russian Federation under Project No. 16.7162.2017/8.9. 

## **References** 

1. E. Schr¨odinger, _An. Phys._ , **79** , 361 (1926). 

2. E. Schr¨odinger, _An. Phys._ , **81** , 109 (1926). 

3. J. B. J. Fourier, _Theorie Analitique de la Chaleur_ (Onevres de Fourier), G. Darbous (Ed.), Gauthier-Villarrs, Paris (1988), Tome premier. 

4. J. M. Combes and A. Grossmann, _Wavelets_ , in: P. Tchamit-chian (Ed.), 2nd ed., Springer, Berlin (1990). 

5. L. Landau, _Z. Phys._ , **45** , 430 (1927). 

6. J. von Neuman, _G¨ottingen Nachricten_ , **11** , 245 (1927). 

7. E. Wigner, _Phys. Rev._ , **40** , 749 (1932). 

8. K. Husimi, _Proc. Phys. Math. Soc. Jpn._ , **22** , 264 (1940). 

9. Y. Kano, _J. Math. Phys._ , **6** , 1913 (1965). 

10. R. J. Glauber, _Phys. Rev._ , **131** , 2766 (1963). 

11. E. C. G. Sudarshan, _Phys. Rev. Lett._ , **10** , 277 (1963). 

12. J. Ville, _Cables et Transmission_ , **2A** , 62 (1948). 

13. L. Cohen, _J. Math. Phys._ , **7** , 781 (1966). 

14. L. Cohen, _Proc. IEEE_ , **77** , 941 (1989). 

15. K.-B. Wolf, _Integral Transforms in Science and Engineering_ , Plenum Press, New York (1979). 

16. J. Radon, _Ber. Sachs. Akad. Wissenschaften_ , **29** , 262 (1917). 

17. S. Mancini, V. I. Man’ko, and P. Tombesi, _Phys. Lett. A_ , **213** , 1 (1996). 

18. A. Ibort, V. I. Man’ko, G. Marmo, et al., _Phys. Scr._ , **84** , 065066 (2011). 

19. M. A. Man’ko, V. I. Man’ko, and R. V. Mendes, _J. Phys. A: Math. Gen._ , **34** , 8321 (2001). 

20. C. Aguirre and R. V. Mendes, “Signal recognition and adapted filtering by noncommutative tomography,” arXiv:1211.5986v1 [physics.data-an] (2012). 

21. R. V. Mendes, H. C. Mendes, and T. Ara´ujo, _Physica A_ , **450** , 1 (2016). 

22. C. Aguirre, G. Franzese, F. Esposito, et al., _Aeolian Res._ , **29** , 12 (2017). 

23. C. Aguirre, P. Pascual, D. Campos, and E. Serrano, _BMC Neurosci._ , **12** , Suppl. 1, 297 (2011). 

24. C. Aguirre, P. Pascual, and E. Serrano, _BMC Neurosci._ , **14** , Suppl. 1, 36 (2013). 

25. S. V. Revenko, _Bull. Exp. Biol. Med._ , **159** , 11 (2015). 

26. V. M. Mikhailov, _Heart Rate Variability: A Novel Glimpse into Old Paradigms_ [in Russian], Neurosoft, Moscow (2017). 

27. R. V. Mendes, _Phys. Scr._ , **90** , 074022 (2015). 

28. V. I. Man’ko and R. V. Mendes, _Phys. Lett. A_ , **263** , 53 (1999). 

29. V. Namias, _J. Inst. Math. Appl._ , **25** , 241 (1980). 

30. H. M. Ozaktas, M. A. Kutay, and D. Mendlovic, _Introduction to the Fractional Fourier Transform and Its Applications_ , in: P. W. Hawkes (Ed.), _Advances in Imaging and Electron Physics_ , Academic Press, San Diego (1999), Vol. 106, p. 239. 

31. H. M. Ozaktas, O. Arikan, M. A. Kutay, and G. Bozdaki, _IEEE Trans. Signal Process._ , **44** , 2141 (1996). 

32. M. J. Janse, _Arch. Mal. Coeur. Vaiss._ , **92** , Spec. No. 1, 9 (1999). 

33. C. Julien, _Cardiovasc. Res._ , **70** , 12 (2006). 

34. H. Antoni, _Zh. Kardiol._ , **81** , Suppl. 4, 111 (1992). 

