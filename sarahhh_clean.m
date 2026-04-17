clc; clear; close all;

MODE    = 'bpsk_cod';
RX_FILE = 'Acquired_IQ_Diff.csv';

% ================= LOAD METADATA =================
load('tx_metadata.mat');

fprintf('=== RX FINAL FIXED | Mode: %s ===\n', upper(MODE));

% ================= LOAD IQ =================
raw      = readmatrix(RX_FILE);
sig_cplx = raw(:,1) + 1j*raw(:,2);
N_rx     = length(sig_cplx);

fprintf('Loaded %d samples\n', N_rx);

% ================= CAPTURE RATE =================
candidate_rates = [64000,128000,200000,256000,400000,800000,1600000];
tx_duration_s = HW_LIMIT / DAC_RATE;

best_rate = candidate_rates(1);
best_score = Inf;

for r = candidate_rates
frames = N_rx / (r * tx_duration_s);
frac = mod(frames,1);
frac = min(frac,1-frac);
if frames >= 0.9 && frac < best_score
best_score = frac;
best_rate = r;
end
end

Fs_cap = best_rate;
sps = round(Fs_cap / DAC_RATE * UPSAMPLE);

fprintf('Fs_cap = %d | sps = %d\n', Fs_cap, sps);

% ================= CFO =================
N_fft = 2^nextpow2(min(length(sig_cplx), 2^17));
sig_sq = sig_cplx(1:N_fft).^2;

S = abs(fft(sig_sq,N_fft));
S(1:5) = 0;

[~,idx] = max(S);

f_cfo = (idx-1)/N_fft;
if f_cfo > 0.5
f_cfo = f_cfo - 1;
end

f_cfo = f_cfo / 2;

t = (0:N_rx-1)';
sig_cfo = sig_cplx .* exp(-1j*2*pi*f_cfo*t);

fprintf('CFO = %.6f\n', f_cfo);

% ================= PN =================
reg = ones(1,7);
pn  = zeros(PN_LEN,1);

for i=1:PN_LEN
pn(i) = reg(end);
fb = xor(reg(7),reg(6));
reg = [fb reg(1:end-1)];
end

pn_up = repelem(2*pn-1, sps);

% ================= MATCHED FILTER =================
mf_kernel = ones(sps,1)/sps;

best_sm = 0;
best_bits = [];
best_mf = [];
best_ss = 0;

for phase = 0:22.5:157.5

```
sig_rot = sig_cfo .* exp(1j*phase*pi/180);

for proj = 1:2

    if proj==1
        sig_use = real(sig_rot);
    else
        sig_use = imag(sig_rot);
    end

    mf = conv(mf_kernel, sig_use);

    % ===== FIXED PEAK SEARCH =====
    xc = conv(mf, flipud(pn_up));

    N_total = PN_LEN + N_enc;
    need_end = floor(sps/2) + (N_total-1)*sps;

    max_valid_xc_idx = (length(mf) - need_end - 1) + length(pn_up) - 1;

    xc_masked = abs(xc);

    xc_masked(max_valid_xc_idx+1:end) = 0;
    xc_masked(1:length(pn_up)-1) = 0;

    [~,pk] = max(xc_masked);

    ss = pk - length(pn_up) + 1;

    if ss < 1 || ss > length(mf)
        continue;
    end

    % ===== SAMPLE SYMBOLS =====
    N_total = PN_LEN + N_enc;
    t_all = (ss + floor(sps/2)) + (0:N_total-1)'*sps;

    valid = t_all >= 1 & t_all <= length(mf);

    if sum(valid) < 50
        continue;
    end

    sym = interp1(1:length(mf), mf, t_all(valid), 'linear');

    bits = double(sym > 0);

    sm = mean(bits(1:PN_LEN) == pn(valid));

    if sm < 0.5
        sm = 1 - sm;
        bits = 1 - bits;
    end

    if sm > best_sm
        best_sm = sm;
        best_bits = bits;
        best_mf = mf;
        best_ss = ss;
    end
end
```

end

fprintf('Best sync = %.2f%%\n', best_sm*100);

% ================= PAYLOAD =================
hard_bits = best_bits(PN_LEN+1 : PN_LEN+N_enc);

% ================= DECODE =================
if strcmp(MODE,'bpsk_cod')
rx_src = double(decode(hard_bits,7,4,'hamming/binary'));
else
rx_src = hard_bits;
end

L = min(length(rx_src), length(src_bits));
ref = src_bits(1:L);

BER = sum(rx_src(1:L) ~= ref)/L;

fprintf('BER = %.5f\n', BER);

% ================= CONSTELLATION =================
figure;
scatter(real(best_mf(1:2000)), zeros(2000,1), '.');
grid on;
title(sprintf('Constellation | BER=%.5f', BER));
