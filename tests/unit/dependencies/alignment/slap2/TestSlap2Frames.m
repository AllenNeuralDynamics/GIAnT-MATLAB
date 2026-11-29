classdef TestSlap2Frames < matlab.unittest.TestCase
    %TESTSLAP2FRAMES Unit tests for slap2Frames and slap2FrameSums.
    %   Uses a struct in place of slap2.Slap2DataFile. Its hMultiDataFiles
    %   holds a small parse plan; getLineData returns a deterministic value
    %   for every (line, cycle, superpixel, channel) and, like the real
    %   reader, returns the channels min:max in file order. makeDiskData also
    %   writes these values to two data files laid out as SLAP2 writes them, so
    %   that the file reader is tested too. Expected images come from a
    %   brute-force loop that follows getImageBatched (or getImages).
    %   Run with: runtests('tests/unit/dependencies/alignment/slap2/TestSlap2Frames.m')

    properties (Constant)
        NR = 12   % dmdPixelsPerRow (image columns)
        NC = 10   % dmdPixelsPerColumn (image rows)
        P = 6     % lines per cycle
        nCycles = 20
    end

    methods (TestClassSetup)
        function addPaths(testCase)
            import matlab.unittest.fixtures.PathFixture
            testsDir = fileparts(mfilename('fullpath'));
            repoRoot = fileparts(fileparts(fileparts(fileparts(fileparts(testsDir)))));
            testCase.applyFixture(PathFixture(fullfile(repoRoot, 'dependencies', 'alignment', 'slap2')));
        end
    end

    methods (Test)
        function testMatchesGetImageWeighting(testCase)
            S2 = testCase.makeData();
            times = [1 7 30 61 120];
            [IM, F] = slap2Frames(S2, [1 2], times, 4);
            [IMref, Fref] = testCase.reference(S2, [1 2], times, 4, 'exp', zeros(testCase.totalLines, 2), [0 1; 1 0]);
            testCase.verifyEqual(isnan(IM), isnan(IMref));
            testCase.verifyEqual(double(IM(~isnan(IM))), IMref(~isnan(IMref)), 'RelTol', 1e-6);
            testCase.verifyEqual(double(F), Fref, 'RelTol', 1e-6);
        end

        function testChannelsInRequestedOrder(testCase)
            S2 = testCase.makeData();
            IM12 = slap2Frames(S2, [1 2], 40, 4);
            IM21 = slap2Frames(S2, [2 1], 40, 4);
            testCase.verifyEqual(IM21(:, :, 1), IM12(:, :, 2));
            testCase.verifyEqual(IM21(:, :, 2), IM12(:, :, 1));
            IM2 = slap2Frames(S2, 2, 40, 4);
            testCase.verifyEqual(IM2, IM12(:, :, 2));
        end

        function testConstantOffsetIsIntegerShift(testCase)
            S2 = testCase.makeData();
            off = testCase.offsets(2 * ones(testCase.totalLines, 1), -1 * ones(testCase.totalLines, 1));
            plain = slap2Frames(S2, 1, 50, 4);
            moved = slap2Frames(S2, 1, 50, 4, CompensateOnline = true, Offsets = off, RefOffset = [0 0]);
            % default mapping: rows follow y (-1), columns follow x (+2)
            expected = nan(size(plain), 'single');
            expected(1:end-1, 3:end) = plain(2:end, 1:end-2);
            testCase.verifyEqual(isnan(moved), isnan(expected));
            testCase.verifyEqual(moved(~isnan(moved)), expected(~isnan(expected)), 'RelTol', single(1e-6));
        end

        function testSwitchWithinWindow(testCase)
            S2 = testCase.makeData();
            n = testCase.totalLines;
            x = zeros(n, 1); y = zeros(n, 1);
            x(53:end) = 1; y(57:end) = -2;      % switches in the middle of cycles
            off = testCase.offsets(x, y);
            map = [0 1; 1 0];
            [IM, F] = slap2Frames(S2, [1 2], [50 55 60], 3, CompensateOnline = true, Offsets = off, RefOffset = [0 0]);
            [IMref, Fref] = testCase.reference(S2, [1 2], [50 55 60], 3, 'exp', [x y], map);
            testCase.verifyEqual(isnan(IM), isnan(IMref));
            testCase.verifyEqual(double(IM(~isnan(IM))), IMref(~isnan(IMref)), 'RelTol', 1e-6);
            testCase.verifyEqual(double(F), Fref, 'RelTol', 1e-6);
        end

        function testSwitchTimingUsesDmdY(testCase)
            % with Offsets.yEff (the y on the DMD), lines are placed by it by
            % default, and by the header y with SwitchTiming 'header'
            S2 = testCase.makeData();
            n = testCase.totalLines;
            x = zeros(n, 1); y = zeros(n, 1); y(57:end) = -2;
            yEff = y; yEff(55:56) = -2;
            off = testCase.offsets(x, y); off.yEff = int16(yEff);
            args = {'CompensateOnline', true, 'Offsets', off, 'RefOffset', [0 0]};
            [IM, F] = slap2Frames(S2, [1 2], [50 55 60], 3, args{:});
            [IMref, Fref] = testCase.reference(S2, [1 2], [50 55 60], 3, 'exp', [x yEff], [0 1; 1 0]);
            testCase.verifyEqual(isnan(IM), isnan(IMref));
            testCase.verifyEqual(double(IM(~isnan(IM))), IMref(~isnan(IMref)), 'RelTol', 1e-6);
            testCase.verifyEqual(double(F), Fref, 'RelTol', 1e-6);
            IMh = slap2Frames(S2, [1 2], [50 55 60], 3, args{:}, 'SwitchTiming', 'header');
            IMhref = testCase.reference(S2, [1 2], [50 55 60], 3, 'exp', [x y], [0 1; 1 0]);
            testCase.verifyEqual(isnan(IMh), isnan(IMhref));
            testCase.verifyEqual(double(IMh(~isnan(IMh))), IMhref(~isnan(IMhref)), 'RelTol', 1e-6);
        end

        function testCycleKernel(testCase)
            S2 = testCase.makeData();
            [IM, F] = slap2Frames(S2, 1, [1 4 20], 1, Kernel = 'cycle');
            [IMref, Fref] = testCase.reference(S2, 1, [1 4 20], 1, 'cycle', zeros(testCase.totalLines, 2), [0 1; 1 0]);
            testCase.verifyEqual(isnan(IM), isnan(IMref));
            testCase.verifyEqual(double(IM(~isnan(IM))), IMref(~isnan(IMref)), 'RelTol', 1e-6);
            testCase.verifyEqual(double(F), Fref, 'RelTol', 1e-6);
        end

        function testRowsAndColsWindow(testCase)
            S2 = testCase.makeData();
            full = slap2Frames(S2, [1 2], [20 40], 4);
            part = slap2Frames(S2, [1 2], [20 40], 4, Rows = 3:8, Cols = 2:10);
            expected = full(3:8, 2:10, :, :);
            testCase.verifyEqual(isnan(part), isnan(expected));
            testCase.verifyEqual(part(~isnan(part)), expected(~isnan(expected)), 'RelTol', single(1e-6));
        end

        function testInvalidSamplesAreSkipped(testCase)
            S2 = testCase.makeData(true);
            [IM, F] = slap2Frames(S2, [1 2], [30 31], 4);
            [IMref, Fref] = testCase.reference(S2, [1 2], [30 31], 4, 'exp', zeros(testCase.totalLines, 2), [0 1; 1 0]);
            testCase.verifyEqual(double(IM(~isnan(IM))), IMref(~isnan(IMref)), 'RelTol', 1e-6);
            testCase.verifyEqual(double(F), Fref, 'RelTol', 1e-6);
        end

        function testPixelsWithOnlyInvalidSamples(testCase)
            % a pixel whose samples are all invalid has no value (NaN) and a
            % weight of exactly 0, as with getImage
            S2 = testCase.makeData('all');
            lines = zeros(testCase.totalLines, 2); map = [0 1; 1 0];
            [IM, F] = slap2Frames(S2, [1 2], [30 31], 4);
            [IMref, Fref] = testCase.reference(S2, [1 2], [30 31], 4, 'exp', lines, map);
            [~, Fall] = testCase.reference(S2, [1 2], [30 31], 4, 'exp', lines, map, false, false);
            onlyInvalid = Fref == 0 & Fall > 0;
            testCase.assertGreaterThan(nnz(onlyInvalid), 0);
            testCase.verifyTrue(all(isnan(IM(repmat(permute(onlyInvalid, [1 2 4 3]), 1, 1, 2, 1))), 'all'));
            testCase.verifyEqual(isnan(IM), isnan(single(IMref)));
            testCase.verifyEqual(double(IM(~isnan(IM))), IMref(~isnan(IMref)), 'RelTol', 1e-6);
            testCase.verifyEqual(double(F), Fref, 'RelTol', 1e-6); % exactly 0 where Fref is
            % the frame sums that extraction uses, which leave out lines exactly dtRead away
            [Num, Den, pix] = slap2FrameSums(S2, [2 1], [30 31], 4, Boundary = 'exclusive');
            [IMs, Fs] = testCase.toImage(Num, Den, pix, 2);
            [IMsRef, FsRef] = testCase.reference(S2, [2 1], [30 31], 4, 'exp', lines, map, true, true);
            testCase.verifyEqual(isnan(IMs), isnan(IMsRef));
            testCase.verifyEqual(Fs, FsRef, 'RelTol', 1e-9);
        end

        function testOnlyValidSampleInKernelTail(testCase)
            % a pixel whose only valid sample is far in the kernel's tail keeps
            % that sample: its weight, exp(-dtRead/dt), can be far below the
            % frame's summed weight, and below the roundoff of a difference of
            % sums. The frame at line 27 (cycle 5, line index 3) reads lines
            % 21:33. Pixel 42 is line index 3's 2nd superpixel and line index
            % 2's 22nd; with those invalid in cycles 5 and 6, its only valid
            % sample is on line 21, 6 lines away.
            S2 = testCase.makeData([5 6]);
            lines = zeros(testCase.totalLines, 2); map = [0 1; 1 0];
            times = [27 28 33];
            for dt = [0.25 0.1]   % tail weights exp(-24) and exp(-60)
                [IM, F] = slap2Frames(S2, [1 2], times, dt);
                [IMref, Fref] = testCase.reference(S2, [1 2], times, dt, 'exp', lines, map);
                testCase.verifyFalse(any(isinf(IM(:))), sprintf('dt %g', dt));
                testCase.verifyEqual(isnan(IM), isnan(single(IMref)), sprintf('dt %g', dt));
                testCase.verifyEqual(double(IM(~isnan(IM))), IMref(~isnan(IMref)), 'RelTol', 1e-6);
                testCase.verifyEqual(double(F), Fref, 'RelTol', 1e-6);
                [r, c] = deal(floor(41 / testCase.NR) + 1, mod(41, testCase.NR) + 1);
                testCase.verifyEqual(double(F(r, c, 1)), exp(-6 / dt), 'RelTol', 1e-6);
                testCase.verifyEqual(double(IM(r, c, :, 1)), IMref(r, c, :, 1), 'RelTol', 1e-6);
                % without the lines exactly dtRead away, it has no valid sample
                [Num, Den, pix] = slap2FrameSums(S2, [1 2], times, dt, Boundary = 'exclusive');
                [IMs, Fs] = testCase.toImage(Num, Den, pix, numel(times));
                [IMsRef, FsRef] = testCase.reference(S2, [1 2], times, dt, 'exp', lines, map, true, true);
                testCase.verifyEqual(isnan(IMs), isnan(IMsRef));
                testCase.verifyEqual(IMs(~isnan(IMs)), IMsRef(~isnan(IMsRef)), 'RelTol', 1e-9);
                testCase.verifyEqual(Fs, FsRef, 'RelTol', 1e-9);
                testCase.verifyEqual(Fs(r, c, 1), 0);
                % the same sums for a subset of pixels (as extraction forms them)
                want = [5 41 42 43 62 101]';
                [NumW, DenW, pixW] = slap2FrameSums(S2, [1 2], times, dt, 'Pixels', want);
                [NumA, DenA, pixA] = slap2FrameSums(S2, [1 2], times, dt);
                [~, loc] = ismember(pixW, pixA);
                testCase.verifyEqual(pixW, intersect(want, pixA));
                testCase.verifyEqual(NumW, NumA(loc, :, :), 'RelTol', 1e-12);
                testCase.verifyEqual(DenW, DenA(loc, :, :), 'RelTol', 1e-12);
            end
        end

        function testNonIntegerLinesError(testCase)
            S2 = testCase.makeData();
            testCase.verifyError(@() slap2Frames(S2, 1, 20.5, 4), 'slap2Frames:nonIntegerLines');
        end

        function testGetImagesSemantics(testCase)
            % Boundary 'exclusive' and MaskInvalid false give getImages' frames:
            % lines exactly dtRead away are left out and invalid samples are summed
            S2 = testCase.makeData(true);
            times = [20 30 31 70];
            [Num, Den, pix] = slap2FrameSums(S2, [2 1], times, 4, Boundary = 'exclusive', MaskInvalid = false);
            [IMref, Fref] = testCase.reference(S2, [2 1], times, 4, 'exp', zeros(testCase.totalLines, 2), [0 1; 1 0], true, false);
            [IM, F] = testCase.toImage(Num, Den, pix, numel(times));
            testCase.verifySize(Den, [numel(pix) numel(times)]);
            testCase.verifyEqual(isnan(IM), isnan(IMref));
            testCase.verifyEqual(IM(~isnan(IM)), IMref(~isnan(IMref)), 'RelTol', 1e-9);
            testCase.verifyEqual(F, Fref, 'RelTol', 1e-9);
        end

        function testPixelsSubset(testCase)
            S2 = testCase.makeData();
            n = testCase.totalLines;
            x = zeros(n, 1); y = zeros(n, 1); x(53:end) = 1; y(57:end) = -2;
            args = {'CompensateOnline', true, 'Offsets', testCase.offsets(x, y), 'RefOffset', [0 0]};
            [NumAll, DenAll, pixAll] = slap2FrameSums(S2, [1 2], [50 55 60], 3, args{:});
            want = [5 17 18 40 41 66 101 119 120]';
            [Num, Den, pix] = slap2FrameSums(S2, [1 2], [50 55 60], 3, args{:}, 'Pixels', want);
            [tf, loc] = ismember(pix, pixAll);
            testCase.verifyTrue(all(tf));
            testCase.verifyEqual(pix, intersect(want, pixAll));
            testCase.verifyEqual(Num, NumAll(loc, :, :), 'RelTol', 1e-12);
            testCase.verifyEqual(Den, DenAll(loc, :, :), 'RelTol', 1e-12);
        end

        function testRejectsChannelsBeyondRecording(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            folder = testCase.applyFixture(TemporaryFolderFixture).Folder;
            S2 = testCase.makeDiskData(folder, false);
            testCase.verifyError(@() slap2Frames(S2, 3, 40, 4), 'slap2Frames:badChannel');
        end

        function testTruncatedFileErrors(testCase)
            % fread pads a partly read last cycle with zeros; that must not pass
            import matlab.unittest.fixtures.TemporaryFolderFixture
            folder = testCase.applyFixture(TemporaryFolderFixture).Folder;
            S2 = testCase.makeDiskData(folder, false);
            fn = S2.hMultiDataFiles.hDataFiles(end).datFileName;
            fid = fopen(fn, 'r'); w = fread(fid, inf, '*int16'); fclose(fid);
            fid = fopen(fn, 'w'); fwrite(fid, w(1:end-7), 'int16'); fclose(fid);
            testCase.verifyError(@() slap2Frames(S2, 1, testCase.totalLines - 2, 1), 'slap2Frames:readFailed');
            % frames that only use cycles before the missing words still read
            IM = slap2Frames(S2, 1, 40, 4);
            testCase.verifyTrue(any(~isnan(IM(:))));
        end

        function testFileReaderMatchesGetLineData(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            folder = testCase.applyFixture(TemporaryFolderFixture).Folder;
            S2 = testCase.makeDiskData(folder, true);
            n = testCase.totalLines;
            x = zeros(n, 1); y = zeros(n, 1); x(53:end) = 1; y(57:end) = -2; x(80:end) = -1;
            off = testCase.offsets(x, y);
            times = [20 50 55 60 72 75 115];   % blocks span both files
            for exclusive = [false true]
                bnd = 'inclusive'; if exclusive, bnd = 'exclusive'; end
                args = {[2 1], times, 3, 'Boundary', bnd, 'MaskInvalid', ~exclusive, ...
                    'CompensateOnline', true, 'Offsets', off, 'RefOffset', [0 0]};
                [Nf, Df, pf] = slap2FrameSums(S2, args{:}, 'Reader', 'file');
                [Ng, Dg, pg] = slap2FrameSums(S2, args{:}, 'Reader', 'getLineData');
                testCase.verifyEqual(pf, pg);
                testCase.verifyEqual(Nf, Ng);
                testCase.verifyEqual(Df, Dg);
                [IM, F] = testCase.toImage(Nf, Df, pf, numel(times));
                [IMref, Fref] = testCase.reference(S2, [2 1], times, 3, 'exp', [x y], [0 1; 1 0], exclusive, ~exclusive);
                testCase.verifyEqual(isnan(IM), isnan(IMref));
                testCase.verifyEqual(IM(~isnan(IM)), IMref(~isnan(IMref)), 'RelTol', 1e-9);
                testCase.verifyEqual(F, Fref, 'RelTol', 1e-9);
            end
            % the default reader is the file reader, also right after another recording was read
            other = testCase.makeDiskData(folder, false, 'other');
            slap2Frames(other, 1, 40, 4);
            [IM1, F1] = slap2Frames(S2, 1, 40, 4);
            [IMref, Fref] = testCase.reference(S2, 1, 40, 4, 'exp', zeros(n, 2), [0 1; 1 0]);
            testCase.verifyEqual(isnan(IM1), isnan(IMref));
            testCase.verifyEqual(double(IM1(~isnan(IM1))), IMref(~isnan(IMref)), 'RelTol', 1e-6);
            testCase.verifyEqual(double(F1), Fref, 'RelTol', 1e-6);
        end

        function testUnlitSamplesAreSkipped(testCase)
            % samples that the line's x offset moves behind the DMD curtain
            % count as invalid: pixels with only such samples are NaN with a
            % weight of exactly 0, the others are the mean of their lit samples
            [S2, cur] = testCase.makeCurtainData();
            times = [10 30 31 50 77 100];
            [IM, F] = slap2Frames(S2, [1 2], times, 4, Offsets = cur.off);
            lines = zeros(testCase.totalLines, 2); map = [0 1; 1 0];
            [IMref, Fref] = testCase.reference(S2, [1 2], times, 4, 'exp', lines, map, false, true, cur);
            [IMraw, Fraw] = testCase.reference(S2, [1 2], times, 4, 'exp', lines, map);
            testCase.verifyEqual(isnan(IM), isnan(single(IMref)));
            testCase.verifyEqual(double(IM(~isnan(IM))), IMref(~isnan(IMref)), 'RelTol', 1e-6);
            testCase.verifyEqual(double(F), Fref, 'RelTol', 1e-6);
            % the curtain takes out some samples, all of some pixels, on both sides
            changed = Fref ~= Fraw;
            testCase.assertGreaterThan(nnz(changed), 0);
            testCase.verifyGreaterThan(nnz(Fref == 0 & Fraw > 0), 0);
            [~, cols] = find(reshape(changed, testCase.NC, []));
            cols = mod(cols - 1, testCase.NR) + 1;
            testCase.verifyTrue(any(cols <= 3) && any(cols >= testCase.NR - 2));
            % the same with the lines exactly dtRead away left out, and for a pixel subset
            [Num, Den, pix] = slap2FrameSums(S2, [2 1], times, 4, Boundary = 'exclusive', Offsets = cur.off);
            [IMs, Fs] = testCase.toImage(Num, Den, pix, numel(times));
            [IMsRef, FsRef] = testCase.reference(S2, [2 1], times, 4, 'exp', lines, map, true, true, cur);
            testCase.verifyEqual(isnan(IMs), isnan(IMsRef));
            testCase.verifyEqual(IMs(~isnan(IMs)), IMsRef(~isnan(IMsRef)), 'RelTol', 1e-9);
            testCase.verifyEqual(Fs, FsRef, 'RelTol', 1e-9);
            want = [1 2 12 13 24 60 61 72 119 120]';
            [NumW, DenW, pixW] = slap2FrameSums(S2, [2 1], times, 4, Boundary = 'exclusive', Offsets = cur.off, Pixels = want);
            [~, loc] = ismember(pixW, pix);
            testCase.verifyEqual(NumW, Num(loc, :, :), 'RelTol', 1e-12);
            testCase.verifyEqual(DenW, Den(loc, :, :), 'RelTol', 1e-12);
        end

        function testUnlitSamplesWithCompensation(testCase)
            % compensation moves the lit samples; the curtain is applied at
            % each sample's position on the DMD, before the move
            [S2, cur] = testCase.makeCurtainData();
            times = [10 30 31 50 77 100];
            map = [0 1; 1 0];
            IM = slap2Frames(S2, [1 2], times, 3, CompensateOnline = true, Offsets = cur.off, RefOffset = [0 0]);
            IMref = testCase.reference(S2, [1 2], times, 3, 'exp', [cur.x cur.y], map, false, true, cur);
            testCase.verifyEqual(isnan(IM), isnan(single(IMref)));
            testCase.verifyEqual(double(IM(~isnan(IM))), IMref(~isnan(IMref)), 'RelTol', 1e-6);
        end

        function testUnlitUsesDmdY(testCase)
            % the shear follows the y on the DMD (Offsets.yEff) when given
            [S2, cur] = testCase.makeCurtainData();
            times = [10 30 31 50 77 100];
            yEff = circshift(cur.y, -4);                  % switches 4 lines early
            off = cur.off; off.yEff = int16(yEff);
            IM = slap2Frames(S2, [1 2], times, 4, Offsets = off);
            lines = zeros(testCase.totalLines, 2); map = [0 1; 1 0];
            curD = cur; curD.y = yEff;
            IMref = testCase.reference(S2, [1 2], times, 4, 'exp', lines, map, false, true, curD);
            IMhdr = testCase.reference(S2, [1 2], times, 4, 'exp', lines, map, false, true, cur);
            testCase.assertNotEqual(isnan(IMref), isnan(IMhdr));
            testCase.verifySameImage(IM, single(IMref));
        end

        function testCurtainOnlyWhereRecorded(testCase)
            % without a curtain in the metadata, or with MaskUnlit false, all
            % samples are used; the curtain is found in a cell array of
            % devices too
            [S2, cur] = testCase.makeCurtainData();
            times = [10 30 31 50];
            plain = slap2Frames(testCase.makeData(), [1 2], times, 4);
            [Num, Den, pix] = slap2FrameSums(S2, [1 2], times, 4, Offsets = cur.off, MaskUnlit = false);
            testCase.verifySameImage(single(testCase.toImage(Num, Den, pix, numel(times))), plain);
            masked = slap2Frames(S2, [1 2], times, 4, Offsets = cur.off);
            testCase.verifyNotEqual(isnan(masked), isnan(plain));
            S2.hMultiDataFiles.metaData.machineConfiguration = num2cell(S2.hMultiDataFiles.metaData.machineConfiguration);
            testCase.verifySameImage(slap2Frames(S2, [1 2], times, 4, Offsets = cur.off), masked);
            S2.hMultiDataFiles.metaData.acquisitionPathName = 'Path2';
            testCase.verifySameImage(slap2Frames(S2, [1 2], times, 4, Offsets = cur.off), plain);
        end

        function testUnlitFileReaderMatchesGetLineData(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            folder = testCase.applyFixture(TemporaryFolderFixture).Folder;
            [~, cur] = testCase.makeCurtainData();
            S2 = testCase.makeDiskData(folder, true);
            S2.hMultiDataFiles.metaData = cur.metaData;
            times = [20 50 55 60 72 75 115];   % blocks span both files
            args = {[2 1], times, 3, 'Offsets', cur.off};
            [Nf, Df, pf] = slap2FrameSums(S2, args{:}, 'Reader', 'file');
            [Ng, Dg, pg] = slap2FrameSums(S2, args{:}, 'Reader', 'getLineData');
            testCase.verifyEqual(pf, pg);
            testCase.verifyEqual(Nf, Ng);
            testCase.verifyEqual(Df, Dg);
            [IM, F] = testCase.toImage(Nf, Df, pf, numel(times));
            [IMref, Fref] = testCase.reference(S2, [2 1], times, 3, 'exp', zeros(testCase.totalLines, 2), [0 1; 1 0], false, true, cur);
            testCase.verifyEqual(isnan(IM), isnan(IMref));
            testCase.verifyEqual(IM(~isnan(IM)), IMref(~isnan(IMref)), 'RelTol', 1e-9);
            testCase.verifyEqual(F, Fref, 'RelTol', 1e-9);
        end
    end

    methods (Access = private)
        function n = totalLines(testCase)
            n = testCase.P * testCase.nCycles;
        end

        function S2 = makeData(testCase, withInvalid)
            if nargin < 2, withInvalid = false; end
            nPx = testCase.NR * testCase.NC;
            % each line samples a band of raster pixels, some twice per cycle, plus one block superpixel
            ids = cell(1, testCase.P);
            for L = 1:testCase.P
                k = (L-1)*20 + (1:25);
                k = mod(k - 1, nPx) + 1;
                ids{L} = uint32([k(:) - 1; nPx + L - 1]);   % 0-based; the last id is not raster
            end
            M = struct();
            M.header = struct('linesPerCycle', testCase.P, 'dmdPixelsPerRow', testCase.NR, ...
                'dmdPixelsPerColumn', testCase.NC);
            M.totalNumLines = testCase.totalLines;
            M.numCycles = testCase.nCycles;
            M.lineFastZIdxs = ones(1, testCase.P);
            M.lineSuperPixelIDs = ids;
            M.getLineData = @(li, ci, ch) TestSlap2Frames.lineData(ids, li, ci, ch, withInvalid);
            S2 = struct('hMultiDataFiles', M);
        end

        function S2 = makeDiskData(testCase, folder, withInvalid, tag)
            % makeData's recording, also written to two data files: a file
            % header, then whole cycles of lines (line header, channel 1 data,
            % channel 2 data) with padding at the end of each cycle
            if nargin < 4, tag = 'rec'; end
            S2 = testCase.makeData(withInvalid);
            M = S2.hMultiDataFiles;
            P = testCase.P; nCh = 2; H = 10; hw = 4; pad = 2;
            nSp = cellfun(@numel, M.lineSuperPixelIDs(:));
            lineWords = hw + nCh * nSp;
            lineHeaderIdxs = H + 1 + [0; cumsum(lineWords(1:end-1))];
            cycleWords = sum(lineWords) + pad;
            M.filename = fullfile(folder, [tag '.dat']);
            M.header.numChannels = nCh;
            M.header.channelsInterleave = false;
            M.header.bytesPerCycle = 2 * cycleWords;
            M.lineHeaderIdxs = lineHeaderIdxs;
            M.lineDataStartIdxs = lineHeaderIdxs + hw;
            M.lineDataNumElements = nCh * nSp;
            fileCycles = {1:12, 13:testCase.nCycles};
            files = struct('datFileName', {}, 'header', {}, 'lineHeaderIdxs', {}, 'numCycles', {});
            for k = 1:numel(fileCycles)
                words = zeros(H + cycleWords * numel(fileCycles{k}), 1, 'int16');
                words(1:H) = int16(-(1:H));
                for j = 1:numel(fileCycles{k})
                    c = fileCycles{k}(j);
                    for L = 1:P
                        d = TestSlap2Frames.lineData(M.lineSuperPixelIDs, L, c, 1:nCh, withInvalid);
                        at = (j - 1) * cycleWords + lineHeaderIdxs(L);
                        words(at + (0:hw-1)) = int16(-100 - L);
                        words(at + hw + (0:numel(d{1}) - 1)) = d{1}(:);
                    end
                end
                fn = fullfile(folder, sprintf('%s-CYCLE-%02d.dat', tag, k));
                fid = fopen(fn, 'w'); fwrite(fid, words, 'int16'); fclose(fid);
                files(k) = struct('datFileName', fn, 'header', M.header, ...
                    'lineHeaderIdxs', lineHeaderIdxs, 'numCycles', numel(fileCycles{k}));
            end
            M.hDataFiles = files;
            S2 = struct('hMultiDataFiles', M);
        end

        function [S2, cur] = makeCurtainData(testCase)
            % makeData's recording with a DMD curtain in its metadata, and
            % header offsets x in -1..2 and y in -1..1 that move pixels of the
            % first and last columns behind it: the last lit column is 10 at
            % the top row and 8 at the bottom one (the line shear), the first
            % lit column 2 at the top and 1 at the bottom
            S2 = testCase.makeData();
            n = testCase.totalLines; NR = testCase.NR; NC = testCase.NC;
            cur.curtain = [0; 9.5 / (NR - 1) + 1 / NR];
            cur.shear = linspace(0.6, -0.6, NC)';
            cur.x = mod(floor((0:n-1)' / 9), 4) - 1;
            cur.y = mod(floor((0:n-1)' / 13), 3) - 1;
            cur.off = testCase.offsets(cur.x, cur.y);
            devices = struct('instanceName', {'DMD1', 'Path1'}, ...
                'instanceClass', {'dabs.generic.ScannedDmd', 'slap2.AcquisitionPath'}, ...
                'configuration', {struct('lineShear', cur.shear), ...
                struct('hDmd', 'DMD1', 'dmdCurtain', cur.curtain)});
            cur.metaData = struct('acquisitionPathName', 'Path1', 'machineConfiguration', devices(:));
            S2.hMultiDataFiles.metaData = cur.metaData;
        end

        function verifySameImage(testCase, a, b)
            testCase.verifyEqual(isnan(a), isnan(b));
            testCase.verifyEqual(a(~isnan(a)), b(~isnan(b)), 'RelTol', 1e-6);
        end

        function [IM, F] = toImage(testCase, Num, Den, pix, nF)
            % images (rows x cols x channels x frames) from slap2FrameSums' sums
            NR = testCase.NR; NC = testCase.NC; nCh = size(Num, 3);
            t = floor((pix - 1) / NR) + 1 + NC * mod(pix - 1, NR);
            IM = nan(NC * NR, nF, nCh); F = zeros(NC * NR, nF);
            IM(t, :, :) = Num ./ Den(:, :, 1);
            F(t, :) = Den(:, :, 1);
            IM = permute(reshape(IM, NC, NR, nF, nCh), [1 2 4 3]);
            F = reshape(F, NC, NR, nF);
        end

        function [IM, F] = reference(testCase, S2, channels, times, dt, kernel, xy, map, exclusive, mask, cur)
            % exclusive: leave out lines exactly dtRead away (getImages); mask:
            % skip invalid samples (getImage); cur (makeCurtainData): also skip
            % samples whose mirror, at the pixel moved by the line's header
            % offsets, is behind the DMD curtain
            if nargin < 9, exclusive = false; end
            if nargin < 10, mask = true; end
            if nargin < 11, cur = []; end
            M = S2.hMultiDataFiles; P = testCase.P; NR = testCase.NR; NC = testCase.NC; nPx = NR * NC;
            n = testCase.totalLines;
            IM = nan(NC, NR, numel(channels), numel(times)); F = zeros(NC, NR, numel(times));
            for f = 1:numel(times)
                if strcmp(kernel, 'exp')
                    dtRead = max(3*dt, P);
                    lns = max(1, times(f) - dtRead):min(n, times(f) + dtRead);
                    if exclusive, lns = lns(abs(times(f) - lns) < dtRead); end
                    w = exp(-abs((times(f) - lns) / dt));
                else
                    lns = ((times(f)-1)*P + 1):(times(f)*P); w = ones(size(lns));
                end
                for k = 1:numel(channels)
                    num = zeros(NC, NR); den = zeros(NC, NR);
                    for j = 1:numel(lns)
                        l = lns(j); L = mod(l-1, P) + 1; c = floor((l-1)/P) + 1;
                        d = M.getLineData(L, c, channels(k)); d = double(d{1}(:, 1));
                        ids = double(M.lineSuperPixelIDs{L}(:)) + 1;
                        shift = map * xy(l, :)';
                        for s = 1:numel(ids)
                            if ids(s) > nPx || (mask && d(s) <= double(intmin('int16'))), continue, end
                            if ~isempty(cur)
                                % the acquisition software's curtain mask, mirror by mirror
                                m = mod(ids(s)-1, NR) + cur.x(l);
                                rm = min(max(floor((ids(s)-1)/NR) + cur.y(l), 0), NC - 1);
                                frac = m / (NR - 1) - cur.shear(rm + 1) / NR;
                                if ~(frac >= cur.curtain(1) + 1 / NR && frac <= cur.curtain(2) - 1 / NR), continue, end
                            end
                            r = floor((ids(s)-1)/NR) + 1 + shift(1); cc = mod(ids(s)-1, NR) + 1 + shift(2);
                            if r < 1 || r > NC || cc < 1 || cc > NR, continue, end
                            num(r, cc) = num(r, cc) + w(j) * d(s);
                            den(r, cc) = den(r, cc) + w(j);
                        end
                    end
                    IM(:, :, k, f) = num ./ den;
                    if k == 1, F(:, :, f) = den; end
                end
            end
        end
    end

    methods (Static)
        function off = offsets(x, y)
            off = struct('x', int16(x), 'y', int16(y), 'z', zeros(numel(x), 1, 'single'));
        end

        function out = lineData(ids, li, ci, ch, withInvalid)
            % channels min(ch):max(ch) in file order, as slap2.util.DataFile.getLineData does
            chs = min(ch):max(ch);
            out = cell(numel(li), 1);
            for i = 1:numel(li)
                k = double(ids{li(i)}(:));
                v = zeros(numel(k), numel(chs));
                for j = 1:numel(chs)
                    v(:, j) = 1000 * chs(j) + 3 * k + 7 * li(i) + 11 * ci(i) + mod(k .* ci(i), 5);
                end
                if isequal(withInvalid, 'all')
                    % every line's 2nd and 22nd superpixels: some raster pixels
                    % (each line's 2nd, which the line before samples as its
                    % 22nd) then have only invalid samples
                    v([2 22], :) = double(intmin('int16'));
                elseif isnumeric(withInvalid) && numel(withInvalid) > 1
                    % the same superpixels, but only in the cycles withInvalid
                    if ismember(ci(i), withInvalid), v([2 22], :) = double(intmin('int16')); end
                elseif withInvalid && mod(ci(i), 3) == 0
                    v(2, :) = double(intmin('int16'));
                end
                out{i} = int16(v);
            end
        end
    end
end
