classdef emdlab_mlib_es_VACOFLUX48_005mm < handle & emdlab_mlib_electricalSteel
    % VACOFLUX 48 | 49Co-49Fe-2V strip, 50 micrometres, final annealed.
    % Default DC curve is an engineering estimate based on 0.35 mm strip.
    % Supply measured normal magnetization data as [H_A_per_m, B_T]:
    %   steel = emdlab_mlib_es_VACOFLUX48_005mm(measuredHB);
    % Apply the stacking factor separately in the machine model.
    %
    % VAC references:
    % [1] https://vacuumschmelze.com/03_Documents/Brochures/Datasheet%20VACOFLUX%2048.pdf
    %     Page 2, physical properties, saturation and loss data.
    % [2] https://vacuumschmelze.com/03_Documents/Brochures/Product%20Information%20Cobalt-Iron%20Alloys.pdf
    %     Page 8, DC properties and Fig. 1, final annealed 0.35 mm strip.

    properties (Constant)
        stripThickness_m = 50e-6
        % VAC [1], 0.05 mm only. Columns: frequency [Hz], Bpk [T], loss [W/kg].
        % Reference points only. No loss law is fitted or activated.
        lossReference = [
              50   1.5    1.0
             400   1.5    9.3
            1000   1.5   28.0
              50   2.0    1.7
             400   2.0   16.0
            1000   2.0   48.0
        ]
    end

    properties (SetAccess = private)
        curveSource
    end

    methods
        function obj = emdlab_mlib_es_VACOFLUX48_005mm(measuredHB)
            obj.gradeName = 'VACOFLUX 48 (0.05 mm)';

            % Bulk properties from [1]. Thermal conductivity at 25 deg C.
            if ismethod(obj,'setThermalConductivity')
                obj.setThermalConductivity(33,'W/mK');
            else
                obj.ThermalConductivity.value = 33;
            end
            obj.ElectricConductivity.value = 1/(0.42e-6); % S/m
            obj.MassDensity.value = 8120;                % kg/m^3
            obj.YoungModulus.value = 200e9;              % Pa

            % Template assumptions, not measured VACOFLUX 48 values.
            obj.HeatCapacity.value = 450;                % J/(kg K)
            obj.PoissonRatio.value = 0.29;
            obj.ElectricPermitivity.value = 8.854e-12;   % F/m

            if nargin == 0
                obj.curveSource = 'Estimated DC curve from VAC 0.35 mm strip';
                obj.hb_curve = obj.referenceHB();
            else
                validateattributes(measuredHB,{'double'},{'real','finite','2d','ncols',2});
                assert(size(measuredHB,1)>=4 && all(measuredHB(1,:)==0) && ...
                    all(diff(measuredHB(:,1))>0) && all(diff(measuredHB(:,2))>0), ...
                    'Supply increasing [H,B] pairs starting at [0,0].');
                nu = measuredHB(2:end,1)./measuredHB(2:end,2);
                assert(nu(end)>nu(end-1) && nu(end)<1/(4*pi*1e-7), ...
                    'Include high-field data with increasing reluctivity below air reluctivity.');
                obj.hb_curve = measuredHB;
                obj.curveSource = 'User-supplied H-B data';
            end
            obj.evalHBCurveRelatedQuantities();
        end
    end

    methods (Static, Access = private)
        function data = referenceHB()
            % Estimated normal magnetization curve, not a hysteresis loop.
            % Below 300 A/m: approximate Fig. 1 shape, constrained near
            % peak relative permeability 18000 from [2].
            % VAC [2] anchors at 300, 800, 1600, 4000, 8000 A/m.
            % At 16000 A/m use 2.305 T in place of the rounded 2.30 T
            % to keep polarization increasing toward 2.35 T induction at
            % 40000 A/m [1]. Intermediate points use PCHIP on J = B-mu0*H.
            % Beyond 40000 A/m hold J constant, so dB/dH = mu0.
            % Extra digits preserve numerical smoothness only.
            %          H [A/m]    B [T]
            data = [
                      0    0.0000000000
                      2    0.0059969612
                      4    0.0137908835
                      6    0.0230863252
                      8    0.0335878446
                     10    0.0450000000
                     12    0.0574482997
                     14    0.0716221079
                     16    0.0880717662
                     18    0.1073476163
                     20    0.1300000000
                     22    0.1594915855
                     24    0.1978458392
                     26    0.2434543001
                     28    0.2947085073
                     30    0.3500000000
                     32    0.4156340502
                     34    0.4947733726
                     36    0.5810956698
                     38    0.6682786447
                     40    0.7500000000
                     42    0.8286078809
                     44    0.9083639071
                     46    0.9858159928
                     48    1.0575120523
                     50    1.1200000000
                     52    1.1739732548
                     54    1.2230399286
                     56    1.2681199750
                     58    1.3101333476
                     60    1.3500000000
                     62    1.3879893043
                     64    1.4238479807
                     66    1.4577120050
                     68    1.4897173529
                     70    1.5200000000
                     72    1.5492412383
                     74    1.5775637685
                     76    1.6042656795
                     78    1.6286450603
                     80    1.6500000000
                     82    1.6691439770
                     84    1.6873601424
                     86    1.7046510942
                     88    1.7210194304
                     90    1.7364677487
                     92    1.7509986471
                     94    1.7646147235
                     96    1.7773185759
                     98    1.7891128021
                    100    1.8000000000
                    102    1.8102011024
                    104    1.8199308622
                    106    1.8291826078
                    108    1.8379496673
                    110    1.8462253690
                    112    1.8540030412
                    114    1.8612760122
                    116    1.8680376101
                    118    1.8742811633
                    120    1.8800000000
                    125    1.8928498631
                    130    1.9042720468
                    135    1.9144823517
                    140    1.9236965785
                    145    1.9321305277
                    150    1.9400000000
                    155    1.9475511530
                    160    1.9548605430
                    165    1.9618895682
                    170    1.9685996271
                    175    1.9749521182
                    180    1.9809084398
                    185    1.9864299903
                    190    1.9914781683
                    195    1.9960143720
                    200    2.0000000000
                    205    2.0036121200
                    210    2.0070588984
                    215    2.0103483812
                    220    2.0134886145
                    225    2.0164876444
                    230    2.0193535169
                    235    2.0220942780
                    240    2.0247179739
                    245    2.0272326505
                    250    2.0296463541
                    255    2.0319671305
                    260    2.0342030259
                    265    2.0363620864
                    270    2.0384523580
                    275    2.0404818867
                    280    2.0424587186
                    285    2.0443908999
                    290    2.0462864765
                    295    2.0481534945
                    300    2.0500000000
                    316    2.0558447822
                    333    2.0619653509
                    350    2.0679901054
                    369    2.0746057663
                    388    2.0810920578
                    409    2.0881044484
                    430    2.0949456552
                    453    2.1022338206
                    477    2.1096013009
                    502    2.1170068145
                    529    2.1246832729
                    557    2.1322761048
                    586    2.1397279259
                    617    2.1472095370
                    650    2.1545997177
                    684    2.1615668769
                    720    2.1681959360
                    758    2.1743209591
                    798    2.1797563140
                    800    2.1800000000
                    840    2.1847581312
                    885    2.1898985917
                    932    2.1950255347
                    981    2.2001052691
                   1033    2.2051972217
                   1087    2.2101565340
                   1145    2.2151069968
                   1205    2.2198142304
                   1269    2.2243666642
                   1336    2.2286088383
                   1407    2.2325133560
                   1481    2.2359284249
                   1559    2.2387965048
                   1600    2.2400000000
                   1642    2.2411134976
                   1728    2.2433233817
                   1820    2.2455851892
                   1916    2.2478354981
                   2017    2.2500852416
                   2124    2.2523408101
                   2236    2.2545654413
                   2354    2.2567636766
                   2479    2.2589356207
                   2610    2.2610460622
                   2747    2.2630800274
                   2893    2.2650626539
                   3046    2.2669470772
                   3207    2.2687298988
                   3376    2.2703960862
                   3554    2.2719418463
                   3742    2.2733627075
                   3940    2.2746488604
                   4000    2.2750000000
                   4148    2.2758317845
                   4368    2.2770191677
                   4598    2.2781998643
                   4842    2.2793873071
                   5097    2.2805597093
                   5367    2.2817282997
                   5650    2.2828769982
                   5949    2.2840108725
                   6264    2.2851225155
                   6595    2.2862056626
                   6943    2.2872583380
                   7310    2.2882819683
                   7696    2.2892733664
                   8000    2.2900000000
                   8103    2.2902376576
                   8532    2.2912032012
                   8982    2.2921765663
                   9457    2.2931643190
                   9957    2.2941648394
                  10483    2.2951795863
                  11037    2.2962129957
                  11621    2.2972707626
                  12235    2.2983568229
                  12882    2.2994828035
                  13562    2.3006579501
                  14279    2.3019020594
                  15034    2.3032342565
                  15829    2.3046809621
                  16000    2.3050000000
                  16665    2.3062579533
                  17546    2.3079563647
                  18473    2.3097782110
                  19450    2.3117313356
                  20478    2.3138165055
                  21560    2.3160369719
                  22699    2.3183941375
                  23899    2.3208891198
                  25162    2.3235158901
                  26492    2.3262688517
                  27892    2.3291357441
                  29367    2.3321027235
                  30919    2.3351429968
                  32553    2.3382274380
                  34273    2.3413147753
                  36085    2.3443548696
                  37992    2.3472775914
                  40000    2.3500000000
                  50000    2.3625663706
                  75000    2.3939822972
                 100000    2.4253982237
                 150000    2.4882300768
                 200000    2.5510619298
                 250000    2.6138937829
                 300000    2.6767256360
                 329000    2.7131681108
            ];
        end
    end
end
