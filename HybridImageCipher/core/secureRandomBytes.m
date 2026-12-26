function b = secureRandomBytes(n)
%SECURERANDOMBYTES  n random bytes from the operating system's cryptographic generator.
%   MATLAB's rand/randi (Mersenne Twister by default) are predictable and must not be
%   used for keys. Linux and macOS: /dev/urandom. Windows: the .NET generator.

    if ispc
        gen = System.Security.Cryptography.RandomNumberGenerator.Create();
        buf = NET.createArray('System.Byte', n);
        gen.GetBytes(buf);
        b = reshape(uint8(buf), [], 1);
    else
        fid = fopen('/dev/urandom', 'r');
        assert(fid >= 0, 'secureRandomBytes:source', 'Cannot open /dev/urandom.');
        b = fread(fid, n, '*uint8');
        fclose(fid);
    end
    assert(numel(b) == n, 'secureRandomBytes:length', 'Too few random bytes were read.');
end
