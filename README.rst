This library is based on SASfit (https://github.com/SASfit/SASfit), whose main contributors are Joachim Kohlbrecher and Ingo Breßler.

The idea with the library is to re-implement the Hankel transform strategies available in SASfit, and provide APIs so they can be called from codebases in different languages, e.g. Python, as well as C (and therefore by SASfit itself).

This work was funded by the `Ada Lovelace Centre at STFC <https://www.sc.stfc.ac.uk/programmes/ada-lovelace-centre-alc/>`_ .

.. image:: docs/images/ALC_logo.png
   :alt: ALC Logo
   :width: 400px
   :align: center
   :target: https://www.sc.stfc.ac.uk/programmes/ada-lovelace-centre-alc/



Documentation
===============

Please note, docs are available at https://libhankel.github.io/libhankel/index.html

Installation for C users
=================================

.. c-installation-start

LibHankel is built and tested on Linux, macOS, and Windows.

**Requirements:**

- Meson >= 1.4.0
- Ninja build tool (package name ``ninja-build`` on Debian/Ubuntu)
- A C compiler and a C++ compiler (e.g. gcc/g++ on Linux, Apple clang on macOS, MinGW-w64 GCC on Windows)

**Note:** Meson must be installed via ``pip`` — the version in most distro package managers is too
old to meet the >= 1.4.0 requirement (so installing through, e.g., ``apt update`` will not work).

**Note:** On Windows, `MinGW-w64 <https://www.mingw-w64.org/>`_ (GCC) is the tested and supported
compiler. The easiest way to install it is via `MSYS2 <https://www.msys2.org/>`_. Make sure the
MinGW ``bin`` directory is on your ``PATH`` before running Meson, or Meson will not find the compiler.

A virtual environment is recommended to avoid modifying system Python
packages:

.. code-block:: bash

   python3 -m venv .venv
   source .venv/bin/activate        # On Windows: .venv\Scripts\activate
   python -m pip install "meson>=1.4.0"

Ninja is generally installed together with Meson. If it isn't, it can be installed with:

.. code-block:: bash

   sudo apt install ninja-build     # Debian / Ubuntu
   brew install ninja               # macOS
   pip install ninja                # Windows


To build and install LibHankel:

.. code-block:: bash

   git clone https://github.com/libhankel/libhankel.git
   cd libhankel
   meson setup build
   meson compile -C build
   meson install -C build

**Note:** On Windows, ``meson install`` places ``liblibhankel.dll`` in the ``bin`` subdirectory of the
install prefix (``C:\Program Files\libhankel\bin`` by default). For executables to find the DLL at
runtime, that directory must be on your ``PATH``. Alternatively, pass a custom prefix when setting
up the build::

   meson setup build --prefix C:\path\to\myproject
   meson install -C build

.. c-installation-end

You can check the installation by running the C examples available through the docs.



Installation for Python users
=================================

.. python-installation-start

The easiest way to install LibHankel is via ``pip``. It can also be installed from source.


Installing via ``pip``
----------------------

Create a virtual environment and install LibHankel:

.. code-block:: bash

   python3 -m venv .venv
   . .venv/bin/activate        # On Windows: .venv\Scripts\activate
   python -m pip install libhankel


Installing from source
----------------------

Install from source to get unreleased changes not yet available on PyPI.

.. code-block:: bash

   git clone https://github.com/libhankel/libhankel.git
   cd libhankel
   python3 -m venv .venv
   . .venv/bin/activate        # On Windows: .venv\Scripts\activate
   python -m pip install .

If creating the virtual environment fails, you may need to install the ``venv`` module first
(adjust the version number to match your Python installation):

.. code-block:: bash

   apt install python3-venv

LibHankel is now installed — see the docs for Python examples to get started.

.. python-installation-end

