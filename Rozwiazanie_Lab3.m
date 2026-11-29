clear
close all
clc

fprintf('LABORATORIUM 3: MODULACJE I KODOWANIE DVB-S2X\n');
fprintf('Skrypt korzysta z funkcji Satellite Communications Toolbox oraz Communications Toolbox.\n\n');

disp('ZADANIE 1. Przeglad modulacji i odwzorowania bitow DVB-S2X')
disp('DVB-S2X definiuje QPSK, 8PSK oraz konstelacje APSK o rozmiarach 8, 16, 32, 64, 128 i 256 punktow. Najwieksza konstelacja ma 256 punktow, czyli 8 bitow na symbol.')
disp('Konstelacja APSK sklada sie z koncentrycznych pierscieni. Parametr gamma opisuje stosunek promienia pierscienia zewnetrznego do promienia wewnetrznego. Liczba punktow na pierscieniu i promienie zależą od wariantu konstelacji.')
disp('Stosunek promieni zalezy od szybkosci kodu, poniewaz dla kazdej szybkosci szuka sie geometrii zapewniajacej dobry kompromis miedzy przeplywnoscia i odpornoscia na bledy.')
disp('APSK jest korzystniejsza od kwadratowego QAM dla nieliniowego wzmacniacza satelitarnego bliskiego nasycenia: pierscieniowy uklad punktow jest mniej wrazliwy na znieksztalcenia amplitudy wzmacniacza.')
fprintf('\n');

disp('ZADANIE 2. Znaczenie parametrow funkcji DVB-S2/S2X')
disp('M to rzad modulacji, czyli liczba punktow konstelacji. Symbol stdSuffix wybiera standard: s2 albo s2x. CodeID wskazuje dopuszczona kombinacje odwzorowania i szybkosci kodu dla danego M i standardu.')
disp('Kilka identyfikatorow moze byc dostepnych dla tego samego M, poniewaz standard dopuszcza rozne szybkosci kodu i geometrie konstelacji przy tej samej liczbie punktow.')
disp('dvbsapskmod wykonuje modulacje i mapowanie na punkty konstelacji. Sam nie dodaje bitow korekcyjnych ani nie wykonuje kodowania LDPC. Zmiana CodeID zmienia konstelacje/mapowanie, a nie dodaje kodowania kanalu.')
fprintf('\n');

disp('ZADANIE 3. Konstelacje trzech wariantow DVB-S2X')
fprintf('Rysowane sa konstelacje 16-APSK dla dwoch roznych CodeID oraz 32-APSK dla trzeciego wariantu.\n\n');

modulationOrders = [16 16 32];
codeIdentifiers = {'2/3', '9/10', '3/4'};
standardSuffix = 's2x';
numberOfSymbols = 1000;

figure('Name', 'Konstelacje APSK DVB-S2X');
tiledlayout(1, 3);

for schemeIndex = 1:numel(modulationOrders)
    modulationOrder = modulationOrders(schemeIndex);
    codeIdentifier = codeIdentifiers{schemeIndex};
    inputSymbols = randi([0 modulationOrder - 1], numberOfSymbols, 1);
    modulatedSymbols = dvbsapskmod(inputSymbols, modulationOrder, standardSuffix, codeIdentifier);

    sortedRadii = sort(abs(modulatedSymbols));
    newRing = [true; diff(sortedRadii) > 1e-6];
    ringIndex = cumsum(newRing);
    ringRadii = accumarray(ringIndex, sortedRadii, [], @mean);
    pointsPerRing = accumarray(ringIndex, 1);

    nexttile
    scatter(real(modulatedSymbols), imag(modulatedSymbols), 12, 'filled')
    axis equal
    grid on
    xlabel('Czesc rzeczywista')
    ylabel('Czesc urojona')
    title(sprintf('M = %d, CodeID = %s', modulationOrder, codeIdentifier))

    fprintf('M = %d, CodeID = %s: liczba pierscieni = %d\n', modulationOrder, codeIdentifier, numel(ringRadii));
    for ring = 1:numel(ringRadii)
        fprintf('  Pierscien %d: liczba punktow = %d, promien = %.6f\n', ring, pointsPerRing(ring), ringRadii(ring));
    end
end

disp('Dla tego samego M zmiana CodeID moze zmienic liczbe punktow na pierscieniach i ich promienie. Szczegoly dla wybranych wariantow sa wypisane powyzej.')
fprintf('\n');

disp('ZADANIE 4. Niekodowane lacze 16-APSK z filtrowaniem RRC')
disp('Skrypt wykonuje dwa przebiegi dla domyslnego CodeID 9/10 i porownawczego 2/3. W kazdym przebiegu moduluje bity, filtruje sygnal, dodaje szum AWGN, filtruje odbiorczo i mierzy BER.')

M = 16;
numberOfBits = 1.2e5;
SNR = 4;
codeIdentifiersForBER = {'9/10', '2/3'};
TxRxfilter.sps = 8;
TxRxfilter.span = 8;
TxRxfilter.rolloff = 0.1;
TxRxfilter.shape = 'Square root';

txFilter = comm.RaisedCosineTransmitFilter( ...
    'Shape', TxRxfilter.shape, ...
    'RolloffFactor', TxRxfilter.rolloff, ...
    'FilterSpanInSymbols', TxRxfilter.span, ...
    'OutputSamplesPerSymbol', TxRxfilter.sps);

rxFilter = comm.RaisedCosineReceiveFilter( ...
    'Shape', TxRxfilter.shape, ...
    'RolloffFactor', TxRxfilter.rolloff, ...
    'FilterSpanInSymbols', TxRxfilter.span, ...
    'InputSamplesPerSymbol', TxRxfilter.sps, ...
    'DecimationFactor', TxRxfilter.sps);

for codeIndex = 1:numel(codeIdentifiersForBER)
    codeIdentifier = codeIdentifiersForBER{codeIndex};
    dataIn = randi([0 1], numberOfBits, 1);

    modulatedSignal = dvbsapskmod(dataIn, M, 's2x', codeIdentifier, 'InputType', 'bit');

    figure('Name', ['Sygnał nadawany, CodeID ' codeIdentifier]);
    scatterplot(modulatedSignal)
    title(['Konstelacja sygnalu nadawanego, CodeID = ' codeIdentifier])

    reset(txFilter);
    txSignal = txFilter(modulatedSignal);
    EsN0 = SNR + 10 * log10(TxRxfilter.sps);
    noisySignal = awgn(txSignal, SNR, 'measured');

    reset(rxFilter);
    rxSignal = rxFilter(noisySignal);

    figure('Name', ['Sygnał odbierany, CodeID ' codeIdentifier]);
    scatterplot(rxSignal)
    title(['Konstelacja sygnalu odebranego, CodeID = ' codeIdentifier])

    dataOut0 = dvbsapskdemod(rxSignal, M, 's2x', codeIdentifier, 'OutputType', 'bit');
    delayTheoretical = TxRxfilter.span * log2(M);
    [correlation, lags] = xcorr(2 * double(dataOut0) - 1, 2 * double(dataIn) - 1);
    [~, correlationIndex] = max(correlation);
    delayXcorr = abs(lags(correlationIndex));

    fprintf('CodeID = %s\n', codeIdentifier);
    fprintf('  Es/N0 na wyjsciu filtru nadawczego = %.2f dB\n', EsN0);
    fprintf('  Opoznienie teoretyczne = %d bitow\n', delayTheoretical);
    fprintf('  Opoznienie z korelacji = %d bitow\n', delayXcorr);

    if delayXcorr >= numel(dataOut0)
        error('Zmierzona wartosc opoznienia jest dluzsza niz strumien odebranych bitow.');
    end

    dataOut = dataOut0(delayXcorr + 1:end);
    minLength = min(numel(dataIn), numel(dataOut));
    numErrors = sum(dataIn(1:minLength) ~= dataOut(1:minLength));
    ber = numErrors / minLength;

    fprintf('  Liczba bledow = %d, BER = %.3e\n\n', numErrors, ber);
end

disp('Opoznienie teoretyczne wynosi span razy log2(M), bo laczne opoznienie pary filtrow wynosi span symboli, a kazdy symbol niesie log2(M) bitow.')
disp('Es/N0 jest o 10*log10(sps) wyzsze od SNR podanego dla probkowanego sygnalu, poniewaz symbol jest reprezentowany przez sps probek.')
disp('Porownanie BER dla CodeID 9/10 i 2/3 pokazuje wplyw zmiany mapowania. Sam CodeID nie wykonuje kodowania kanalu, dlatego nie nalezy oczekiwac zysku kodowego LDPC.')
fprintf('\n');

disp('ZADANIE 5. Wplyw kodu LDPC na BER dla QPSK')
disp('Symulacja koduje ramki DVB-S2 LDPC, moduluje QPSK, dodaje szum, wykonuje miekkie demodulowanie i dekodowanie LDPC. Dla kazdej szybkosci kody symulacja konczy sie na danym Es/N0 po uzyskaniu zera bledow.')
fprintf('To zadanie moze wykonywac sie kilka minut.\n\n');

M = 4;
codeRates = {'1/4', '1/3', '1/2', '2/3', '3/4', '4/5', '5/6', '8/9', '9/10'};
EsN0dB = -4:0.5:10;
maximumDecoderIterations = 20;
numberOfFrames = 4;
BER = nan(numel(EsN0dB), numel(codeRates));

for codeRateIndex = 1:numel(codeRates)
    parityCheckMatrix = dvbsLDPCPCM(codeRates{codeRateIndex});
    encoderConfiguration = ldpcEncoderConfig(parityCheckMatrix);
    decoderConfiguration = ldpcDecoderConfig(parityCheckMatrix);
    informationBitsPerFrame = encoderConfiguration.NumInformationBits;

    for snrIndex = 1:numel(EsN0dB)
        data = randi([0 1], informationBitsPerFrame, numberOfFrames, 'int8');
        encodedData = ldpcEncode(data, encoderConfiguration);
        modulatedSignal = qammod(encodedData(:), M, 'InputType', 'bit', 'UnitAveragePower', true);
        [receivedSignal, noiseVariance] = awgn(modulatedSignal, EsN0dB(snrIndex));
        softBits = qamdemod(receivedSignal, M, ...
            'InputType', 'approxllr', ...
            'UnitAveragePower', true, ...
            'NoiseVariance', noiseVariance);
        decodedBits = ldpcDecode(reshape(softBits, [], numberOfFrames), ...
            decoderConfiguration, maximumDecoderIterations);

        BER(snrIndex, codeRateIndex) = nnz(data ~= decodedBits) / numel(data);
        fprintf('R = %s, Es/N0 = %.1f dB, BER = %.3e\n', ...
            codeRates{codeRateIndex}, EsN0dB(snrIndex), BER(snrIndex, codeRateIndex));

        if BER(snrIndex, codeRateIndex) == 0
            break
        end
    end
end

uncodedData = randi([0 1], 1e6, 1);
uncodedQPSKBER = zeros(size(EsN0dB));
for snrIndex = 1:numel(EsN0dB)
    transmittedSymbols = qammod(uncodedData, M, 'InputType', 'bit', 'UnitAveragePower', true);
    receivedSymbols = awgn(transmittedSymbols, EsN0dB(snrIndex));
    detectedBits = qamdemod(receivedSymbols, M, 'InputType', 'bit', 'UnitAveragePower', true);
    uncodedQPSKBER(snrIndex) = mean(detectedBits ~= uncodedData);
end

figure('Name', 'BER dla QPSK i kodow LDPC');
semilogy(EsN0dB, BER, '-o', 'LineWidth', 1.2)
hold on
semilogy(EsN0dB, uncodedQPSKBER, 'k--', 'LineWidth', 1.5)
grid on
ylim([1e-6 1])
xlabel('E_s/N_0 (dB)')
ylabel('BER')
legend([strcat('R = ', codeRates), {'QPSK bez kodowania'}], 'Location', 'southwest')
title('DVB-S2 LDPC + QPSK w kanale AWGN')
saveas(gcf, 'Lab3_BER_QPSK_LDPC.png')

requiredEsN0dB = nan(1, numel(codeRates));
spectralEfficiency = nan(1, numel(codeRates));
for codeRateIndex = 1:numel(codeRates)
    firstBelowThreshold = find(BER(:, codeRateIndex) < 1e-5 & ~isnan(BER(:, codeRateIndex)), 1, 'first');
    codeRateParts = sscanf(codeRates{codeRateIndex}, '%d/%d');
    numericCodeRate = codeRateParts(1) / codeRateParts(2);
    spectralEfficiency(codeRateIndex) = numericCodeRate * log2(M);

    if ~isempty(firstBelowThreshold)
        requiredEsN0dB(codeRateIndex) = EsN0dB(firstBelowThreshold);
    end
end

fprintf('\nWyniki dla BER < 1e-5:\n');
fprintf('%-8s %-22s %-18s %-14s\n', 'Rate', 'Eta [bit/symbol]', 'Es/N0 [dB]', 'Eb/N0 [dB]');
for codeRateIndex = 1:numel(codeRates)
    if isfinite(requiredEsN0dB(codeRateIndex))
        requiredEbN0dB = requiredEsN0dB(codeRateIndex) - 10 * log10(spectralEfficiency(codeRateIndex));
        fprintf('%-8s %-22.4f %-18.2f %-14.2f\n', codeRates{codeRateIndex}, ...
            spectralEfficiency(codeRateIndex), requiredEsN0dB(codeRateIndex), requiredEbN0dB);
    else
        fprintf('%-8s %-22.4f %-18s %-14s\n', codeRates{codeRateIndex}, ...
            spectralEfficiency(codeRateIndex), 'brak wyniku', 'brak wyniku');
    end
end

figure('Name', 'Efektywnosc widmowa i wymagane Es/N0');
validRates = isfinite(requiredEsN0dB);
plot(spectralEfficiency(validRates), requiredEsN0dB(validRates), 'o-', 'LineWidth', 1.5)
grid on
xlabel('Efektywnosc widmowa eta [bit/symbol]')
ylabel('Wymagane E_s/N_0 [dB] dla BER < 10^{-5}')
title('Efektywnosc widmowa a wymagany Es/N0')

referenceIndex = find(uncodedQPSKBER < 1e-5, 1, 'first');
if isempty(referenceIndex)
    uncodedQPSKEsN0dB = NaN;
    fprintf('\nW zakresie symulacji nie uzyskano BER QPSK bez kodowania ponizej 1e-5.\n');
else
    uncodedQPSKEsN0dB = EsN0dB(referenceIndex);
    uncodedQPSKEbN0dB = uncodedQPSKEsN0dB - 10 * log10(log2(M));
    fprintf('\nNiekodowane QPSK: wymagane Es/N0 = %.2f dB, Eb/N0 = %.2f dB.\n', ...
        uncodedQPSKEsN0dB, uncodedQPSKEbN0dB);

    for codeRateIndex = [3 9]
        if isfinite(requiredEsN0dB(codeRateIndex))
            codedEbN0dB = requiredEsN0dB(codeRateIndex) - 10 * log10(spectralEfficiency(codeRateIndex));
            codingGain = uncodedQPSKEbN0dB - codedEbN0dB;
            fprintf('R = %s: Eb/N0 = %.2f dB, zysk wzgledem niekodowanego QPSK = %.2f dB.\n', ...
                codeRates{codeRateIndex}, codedEbN0dB, codingGain);
        else
            fprintf('R = %s: nie wyznaczono progu BER w badanym zakresie Es/N0.\n', codeRates{codeRateIndex});
        end
    end
end

disp('Eta = R*log2(M), czyli liczba bitow informacyjnych przypadajacych na symbol. Eb/N0 wyznaczono jako Es/N0 - 10*log10(eta).')
disp('Wyniki moga byc nieco gorsze od tabeli standardu, bo symulacja ma skonczona liczbe ramek i iteracji dekodera, a wartosc progowa jest odczytywana z siatki Es/N0 co 0.5 dB.')
disp('Krzywe LDPC maja charakter wodospadowy: po przekroczeniu progu pracy dekodera liczba bledow szybko maleje. Niekodowane QPSK nie ma takiego progu dekodera.')

clearSkyEsN0dB = NaN;
disp('Aby ocenic zanik deszczowy 6 dB, wpisz ponizej wartosc Es/N0 w bezchmurnych warunkach i uruchom ponownie od tego miejsca.')
if isfinite(clearSkyEsN0dB)
    rainEsN0dB = clearSkyEsN0dB - 6;
    fprintf('Es/N0 w deszczu wynosi %.2f dB.\n', rainEsN0dB);
    for codeRateIndex = 1:numel(codeRates)
        if isfinite(requiredEsN0dB(codeRateIndex)) && requiredEsN0dB(codeRateIndex) <= rainEsN0dB
            fprintf('Rate %s: prog BER jest osiagalny w deszczu.\n', codeRates{codeRateIndex});
        end
    end
else
    disp('Bez podanej wartosci Es/N0 w bezchmurnych warunkach nie da sie wskazac konkretnych szybkosci, ktore utrzymaja lacze.')
end
disp('W systemie ACM nadajnik dobiera najwyzsza szybkosc kodu i modulacje osiagalna przy aktualnym SNR. Podczas zaniku 6 dB przechodzi na odporniejszy wariant o nizszej przeplywnosci, a po poprawie warunkow moze wrocic do szybszego wariantu.')
