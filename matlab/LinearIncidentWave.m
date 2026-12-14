%obj = LINEARINCIDENTWAVE()
%LinearIncidentWave Matlab interface to the LinearIncidentWave Class from the FreeSurfaceHydrodynamics Libarry
%https://github.com/hamilton8415/FreeSurfaceHydrodynamics
%
% Constructor:
%   [obj] = LinearIncidentWave();
%      Newly constructed object has no wave components added.
%
% Methods:
%   obj.SetDepth(depth_value)
%      Sets water depth, negative values specify infinite water depth, which is the default if this method is not called.
%
%   obj.SetSeed(seed_value)
%      Sets the seed value for random number generator, useful if one wants the same wave phases for each run of the program.
%
%   obj.SetToMonoChromatic(Amplitude, Period, Phase, Direction)
%      Adds the specified single-frequency wave to the wave-field.
%           Amplitude = Wave Amplitude in meters.
%           Period = Wave Period in seconds.
%           Direction = Wave-Direction in radians
%      This can be called repeatedly to build up a wave-field with the desired characteristics
%
%   obj.SetToPiersonMoskowitzSpectrum(SigWaveHeight, Direction)
%   obj.SetToPiersonMoskowitzSpectrum(SigWaveHeight, Direction, NumPhases)
%      Adds a wave with the specified Pierson Moskowitz spectrum to the wave-field.
%           SigWaveHeight = Significant Wave Height in meters.
%           Direction = Wave-Direction in radians
%           NumPhases (optional) = The number of phases to use to create a time-domain representation of the spectrum.  Default = 750 if not specified.
%      This can be called repeatedly to build up a wave-field with the desired characteristics
%
%   obj.SetToPiersonMoskowitzSpectrum(SigWaveHeight, Direction)
%   obj.SetToPiersonMoskowitzSpectrum(SigWaveHeight, Direction, NumPhases)
%      Adds a wave with the specified Pierson Moskowitz spectrum to the wave-field.
%           SigWaveHeight = Significant Wave Height in meters.
%           Direction = Wave-Direction in radians
%           NumPhases (optional) = The number of phases to use to create a time-domain representation of the spectrum.  Default = 750 if not specified.
%      This can be called repeatedly to build up a wave-field with the desired characteristics
%
%    obj.SetToPiersonMoskowitzSpectrumWithCos2Spreading(SigWaveHeight, Direction, SpreadingFactor, NumSectors)
%    obj.SetToPiersonMoskowitzSpectrumWithCos2Spreading(SigWaveHeight, Direction, NumPhases,SpreadingFactor, NumSectors)
%      Adds a wave with the specified Pierson Moskowitz spectrum to the wave-field.
%           SigWaveHeight = Significant Wave Height in meters.
%           Direction = Center of Wave-Direction in radians.
%           NumPhases (optional) = The number of phases to use to create a time-domain representation of the spectrum.  Default = 750 if not specified.
%           SpreadingFactor = Amount of wave-spreading around primary direction.
%           NumSectors = The number of wave-trains that make up the directional wave-field.
%      This can be called repeatedly to build up a wave-field with the desired characteristics
%
%    This is a help-file for the interface to a compiled MEX-file.

classdef LinearIncidentWave < handle

    properties (Access = private)
        ObjectHandle % Holds the uint64 representation of the C++ pointer
    end

    methods
        % Constructor
        function obj = LinearIncidentWave()
            % Call MEX to instantiate C++ object
            obj.ObjectHandle = LinearIncidentWave_mex('New');
        end

        %SetSeed method
        function SetSeed(obj, val)
            LinearIncidentWave_mex('SetSeed', obj.ObjectHandle, val);
        end

        %SetDepth method
        function SetDepth(obj, val)
            LinearIncidentWave_mex('SetDepth', obj.ObjectHandle, val);
        end

        %SetToMonoChromatic method
        function SetToMonoChromatic(obj, A, T, phase, beta)
            LinearIncidentWave_mex('SetToMonoChromatic', obj.ObjectHandle, A, T, phase, beta);
        end

        %SetToPiersonMoskowitzSpectrum method
        function SetToPiersonMoskowitzSpectrum(obj, varargin)

            if (nargin == 3) % (double Hs, double beta)
                LinearIncidentWave_mex('SetToPiersonMoskowitzSpectrum', obj.ObjectHandle, ...
                    varargin{1}, varargin{2});
            end

            if (nargin == 4) % (double Hs, double beta, int n_phases)
                LinearIncidentWave_mex('SetToPiersonMoskowitzSpectrum', obj.ObjectHandle, ...
                    varargin{1}, varargin{2}, varargin{3});
            end

        end

        %SetToPiersonMoskowitzSpectrumWithCos2Spreading method
        function SetToPiersonMoskowitzSpectrumWithCos2Spreading(obj, varargin)

            if (nargin == 5) % (double Hs, double beta,  int spreading_factor, int n_sectors)
                LinearIncidentWave_mex('SetToPiersonMoskowitzSpectrumWithCos2Spreading', obj.ObjectHandle, ...
                    varargin{1}, varargin{2}, varargin{3}, varargin{4});
            end

            if (nargin == 6) % (double Hs, double beta, int n_phases  int spreading_factor, int n_sectors)
                LinearIncidentWave_mex('SetToPiersonMoskowitzSpectrumWithCos2Spreading', obj.ObjectHandle, ...
                    varargin{1}, varargin{2}, varargin{3}, varargin{4}, varargin{5});
            end

        end

        %SetToBretschneiderSpectrum method
        function SetToBretschneiderSpectrum(obj, varargin)

            if (nargin == 4) % (double Hs, double beta)
                LinearIncidentWave_mex('SetToBretschneiderSpectrum', obj.ObjectHandle, ...
                    varargin{1}, varargin{2}, varargin{3});
            end

            if (nargin == 5) % (double Hs, double beta, int n_phases)
                LinearIncidentWave_mex('SetToBretschneiderSpectrum', obj.ObjectHandle, ...
                    varargin{1}, varargin{2}, varargin{3}, varargin{4});
            end

        end

        %SetToBretschneiderSpectrumWithCos2Spreading method
        function SetToBretschneiderSpectrumWithCos2Spreading(obj, varargin)

            if (nargin == 6) % (double Hs, double beta,  int spreading_factor, int n_sectors)
                LinearIncidentWave_mex('SetToBretschneiderSpectrumWithCos2Spreading', obj.ObjectHandle, ...
                    varargin{1}, varargin{2}, varargin{3}, varargin{4}, varargin{5});
            end

            if (nargin == 7) % (double Hs, double beta, int n_phases  int spreading_factor, int n_sectors)
                LinearIncidentWave_mex('SetToBretschneiderSpectrumWithCos2Spreading', obj.ObjectHandle, ...
                    varargin{1}, varargin{2}, varargin{3}, varargin{4}, varargin{5}, varargin{6});
            end

        end

        % eta method
        function varargout = eta(obj, varargin)

            if (nargout == 1)

                if (nargin == 4)
                    varargout{1} = LinearIncidentWave_mex('eta', obj.ObjectHandle, ...
                        varargin{1}, varargin{2}, varargin{3});
                end

                if (nargin == 5)
                    varargout{1} = LinearIncidentWave_mex('eta', obj.ObjectHandle, ...
                        varargin{1}, varargin{2}, varargin{3}, varargin{4});
                end

            end

            if (nargout == 3)

                if (nargin == 4)
                    [varargout{1} varargout{2} varargout{3}] = LinearIncidentWave_mex('eta', obj.ObjectHandle, ...
                        varargin{1}, varargin{2}, varargin{3});
                end

                if (nargin == 5)
                    [varargout{1} varargout{2} varargout{3}] = LinearIncidentWave_mex('eta', obj.ObjectHandle, ...
                        varargin{1}, varargin{2}, varargin{3}, varargin{4});
                end

            end

            if (nargout == 5)

                if (nargin == 4)
                    [varargout{1} varargout{2} varargout{3} varargout{4} varargout{5}] = ...
                        LinearIncidentWave_mex('eta', obj.ObjectHandle, varargin{1}, varargin{2}, varargin{3});
                end

                if (nargin == 5)
                    [varargout{1} varargout{2} varargout{3} varargout{4} varargout{5}] = ...
                        LinearIncidentWave_mex('eta', obj.ObjectHandle, ...
                        varargin{1}, varargin{2}, varargin{3}, varargin{4});
                end

            end

        end

        % etadot method
        function varargout = etadot(obj, varargin)
            %if(nargout == 1)
            if (nargin == 4)
                [varargout{1}] = LinearIncidentWave_mex('etadot', ...
                    obj.ObjectHandle, varargin{1}, varargin{2}, varargin{3});
            end

            if (nargin == 5)
                [varargout{1}] = LinearIncidentWave_mex('etadot', ...
                    obj.ObjectHandle, varargin{1}, varargin{2}, varargin{3}, varargin{4});
            end

            %end
        end

        % vel method
        function varargout = vel(obj, varargin)
            %if(nargout == 1)
            if (nargin == 5)
                [varargout{1} varargout{2} varargout{3}] = LinearIncidentWave_mex('vel', ...
                    obj.ObjectHandle, varargin{1}, varargin{2}, varargin{3}, varargin{4});
            end

            if (nargin == 6)
                [varargout{1} varargout{2} varargout{3}] = LinearIncidentWave_mex('vel', ...
                    obj.ObjectHandle, varargin{1}, varargin{2}, varargin{3}, varargin{4}, varargin{5});
            end

            %end
        end

        % MajorVersionNumber method
        function val = MajorVersionNumber(obj)
            val = LinearIncidentWave_mex('MajorVersionNumber', obj.ObjectHandle);
        end

        % MinorVersionNumber method
        function val = MinorVersionNumber(obj)
            val = LinearIncidentWave_mex('MinorVersionNumber', obj.ObjectHandle);
        end

        % PatchVersionNumber method
        function val = PatchVersionNumber(obj)
            val = LinearIncidentWave_mex('PatchVersionNumber', obj.ObjectHandle);
        end

        function disp(obj)
            if ~isscalar(obj)
                builtin('disp', obj);
                return;
            end
            fprintf('%s', LinearIncidentWave_mex('toString', obj.ObjectHandle)); 
        end

        function SetCoordSysType(obj, cs)
            cs = validatestring(char(cs), {'ENU', 'NED'}, 'SetCoordSysType', 'CoordSys');
            LinearIncidentWave_mex('SetCoordSysType', obj.ObjectHandle, cs);
        end

        function SetWaveDirConvention(obj, conv)
            conv = validatestring(char(conv), {'Cartesian', 'Meteorological'}, ...
                'SetWaveDirConvention', 'Convention');
            LinearIncidentWave_mex('SetWaveDirConvention', obj.ObjectHandle, conv);
        end

        function ret = m_Spectrum(obj)
            ret = LinearIncidentWave_mex('m_Spectrum', obj.ObjectHandle);
        end

        function ret = m_A(obj)
            ret = LinearIncidentWave_mex('m_A', obj.ObjectHandle);
        end
        
        function ret = m_omega(obj)
            ret = LinearIncidentWave_mex('m_omega', obj.ObjectHandle);
        end
        
        function ret = m_k(obj)
            ret = LinearIncidentWave_mex('m_k', obj.ObjectHandle);
        end

        function ret = m_phases(obj)
            ret = LinearIncidentWave_mex('m_phases', obj.ObjectHandle);
        end

        function ret = m_beta(obj)
            ret = LinearIncidentWave_mex('m_beta', obj.ObjectHandle);
        end

        function ret = m_Hs(obj)
            ret = LinearIncidentWave_mex('m_Hs', obj.ObjectHandle);
        end

        function ret = m_Tp(obj)
            ret = LinearIncidentWave_mex('m_Tp', obj.ObjectHandle);
        end


        % Destructor (triggers automatically when MATLAB clears the object)
        function delete(obj)

            if ~isempty(obj.ObjectHandle)
                LinearIncidentWave_mex('Delete', obj.ObjectHandle);
                obj.ObjectHandle = [];
            end

        end

    end

end
