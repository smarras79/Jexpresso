
# In-place real transform of FFTW for arrays of size `dims`, one kind per axis:
# FFTW.RODFT00 (sine series, interior points) or FFTW.REDFT00 (cosine series, end
# points included). FFTW measures its algorithms the first time a size is planned
# and remembers the result, so planning the same size again is cheap.
fft_real_plan(dims, kinds) = FFTW.plan_r2r!(zeros(Float64, dims), kinds; flags = FFTW.MEASURE)
