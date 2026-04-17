clc; clear; close all;
load('tx_metadata.mat');

rx = readmatrix('Acquired_IQ_Diff.csv');
if size(rx,2)>1, rx = rx(:,1); end
rx = rx(:);

rx = rx - mean(rx);
rx = rx / max(abs(rx));

disp(length(rx));

win = 1000;
e = movmean(rx.^2, win);
th = 0.1 * max(e);

idx = find(e > th);
rx = rx(idx(1):idx(end));

disp(length(rx));

N = length(rx);
Nfft = 2^nextpow2(N);

sq = rx.^2;
F = abs(fft(sq, Nfft));
F(1:5) = 0;

[~,k] = max(F);
f = (k-1)/Nfft;
if f > 0.5, f = f - 1; end
f = f/2;

t = (0:N-1)';
rx = real(rx .* exp(-1j*2*pi*f*t));

Nsym = PN_LEN + N_enc;
sps = length(rx) / Nsym;
disp(sps);

pn_up = repelem(2*pn - 1, UPSAMPLE);
c = abs(conv(rx, flip(pn_up), 'same'));
[~, p] = max(c);

best = 0;
best_sig = zeros(N_enc,1);

for off = -10:10

    for shift = 0:round(sps)-1

        vals = zeros(Nsym,1);

        for n = 1:Nsym
            start = round(p + off + shift + (n-1)*sps);
            stop  = round(start + sps - 1);

            start = max(1, start);
            stop  = min(length(rx), stop);

            vals(n) = mean(rx(start:stop));   % 🔥 integrate symbol
        end

        test = double(vals(1:PN_LEN) > 0);
        m = sum(test == pn);

        if m > best
            best = m;
            best_sig = vals(PN_LEN+1:end);
        end
    end
end

disp(['PN = ', num2str(best)]);

if best < PN_LEN/2
    best_sig = -best_sig;
end

bits = double(best_sig > 0);
dec = double(decode(bits,7,4,'hamming/binary'));

L = min(length(dec), length(src_bits));
BER = sum(dec(1:L) ~= src_bits(1:L)) / L;

disp(['BER = ', num2str(BER)]);
disp(['Accuracy = ', num2str((1-BER)*100)]);