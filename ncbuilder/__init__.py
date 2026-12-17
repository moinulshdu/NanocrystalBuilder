"""Nanocrystal Builder - atomistic nanocrystal models (.xyz) from CIF files."""
__version__ = "2.0.2"
__date__ = "December 2026"
__author__ = "moinulshdu"
__email__ = "moinulshdu@gmail.com"

APP_NAME = "Nanocrystal Builder"

# Who made what. Shown in Help > About and in the README.
__concept__ = (
    "The idea, features and design of Nanocrystal Builder are by moinulshdu, "
    "who directed its development, supplied the original model scripts and "
    "decided what the app should do."
)
__ai_assistance__ = (
    "The code and documentation were written with the help of Claude, "
    "an AI assistant made by Anthropic (models: Claude Fable 5.2, "
    "\"claude-fable-5-2\", from November 2026, and Claude Opus 5.5, "
    "\"claude-opus-5-5\", for versions 1.4 to 2.0 and the web app in December 2026), "
    "following moinulshdu's instructions."
)
__license_note__ = (
    "Nanocrystal Builder is free for anyone to use, share and build upon. "
    "If it helps your work, a kind acknowledgment of the developer would be warmly "
    "appreciated. Questions, ideas and feedback are always welcome by email."
)


def acknowledgment():
    """Ready-made line for papers, posters and slides."""
    return ("Structure models built with Nanocrystal Builder %s by %s (%s)."
            % (__version__, __author__, __email__))
