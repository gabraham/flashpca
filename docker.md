
# Docker howto

(Assuming docker is installed correctly)

Get the source code, which includes a [Dockerfile](Dockerfile), and build the
container. This compiles flashpca (using Eigen and Boost from Ubuntu 24.04, and
Spectra 1.2.0) and runs its tests:
```bash
$ git clone https://github.com/gabraham/flashpca
$ cd flashpca
$ docker build -t flashpca .
```

Run the container and bind a local directory that contains your data, e.g.,
`~/Data/HapMap3`:
```bash
$ docker run -it -v ~/HapMap3:/home/flashpca-user/data flashpca
```

Run flashpca in the container:
```bash
flashpca-user@6dd9f366b298:~$ cd data
flashpca-user@6dd9f366b298:~/data$ flashpca --bfile chr22
[Mon May 11 11:13:30 2020] arguments: flashpca /home/flashpca-user/flashpca/flashpca --bfile chr22
[Mon May 11 11:13:30 2020] Start flashpca (version 2.1)
[Mon May 11 11:13:30 2020] blocksize: 302 (2312112 bytes per block)
[Mon May 11 11:13:30 2020] PCA begin
[Mon May 11 11:13:30 2020] PCA done
[Mon May 11 11:13:30 2020] Writing 10 eigenvalues to file eigenvalues.txt
[Mon May 11 11:13:30 2020] Writing 10 eigenvectors to file eigenvectors.txt
[Mon May 11 11:13:30 2020] Writing 10 PCs to file pcs.txt
[Mon May 11 11:13:31 2020] Writing 10 proportion variance explained to file pve.txt
[Mon May 11 11:13:31 2020] Goodbye!
```

