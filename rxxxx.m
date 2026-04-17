clc; clear; close all;

load('tx_metadata.mat');

rx = readmatrix('Acquired_IQ_Diff.csv');
if size(rx,2)>1
rx = rx(:,1);
end
rx = rx(:);

disp(length(rx));

% ===== SCALE =====
rx = interp1(linspace(1,length(rx),length(rx)), rx, ...
linspace(1,length(rx),HW_LIMIT), 'linear');

rx = rx(:);

% ===== NORMALIZE =====
rx = rx - mean(rx);
rx = rx / max(abs(rx));

% ===== CFO =====
N = length(rx);
Nfft = 2^nextpow2(N);

sq = rx.^2;
F = abs(fft(sq,Nfft));
F(1:5)=0;

[~,k]=max(F);

f = (k-1)/Nfft;
if f>0.5
f = f-1;
end
f = f/2;

t = (0:N-1)';
rx = real(rx .* exp(-1j*2*pi*f*t));

% ===== SYNC =====
pn_up = repelem(2*pn-1, UPSAMPLE);
c = abs(conv(rx, flip(pn_up), 'same'));

[~,p] = max(c);

start = p - length(pn_up) + 1;
if start<1
start=1;
end

best = 0;
best_sig = zeros(N_enc,1);

% ===== BIG SEARCH (KEY FIX) =====
for off=-20:20

```
for shift = 0:UPSAMPLE-1

    idx = start + shift + off + (0:(PN_LEN+N_enc-1))*UPSAMPLE;
    idx = round(idx);
    idx = max(1,min(idx,length(rx)));

    s = rx(idx);

    test = double(s(1:PN_LEN)>0);
    m = sum(test==pn);

    if m>best
        best=m;
        best_sig = s(PN_LEN+1:end);
    end

end
```

end

disp(['Best PN = ', num2str(best)]);

% ===== PHASE =====
if best < PN_LEN/2
best_sig = -best_sig;
end

% ===== DEMOD =====
bits = double(best_sig>0);
dec = double(decode(bits,7,4,'hamming/binary'));

% ===== BER =====
L = min(length(dec),length(src_bits));
BER = sum(dec(1:L)~=src_bits(1:L))/L;

disp(['BER = ', num2str(BER)]);
disp(['Accuracy = ', num2str((1-BER)*100)]);

% ===== PLOT =====
figure;
scatter(best_sig(1:2000), zeros(2000,1), '.');
grid on;
