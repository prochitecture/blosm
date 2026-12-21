"""Bounded, Blender-independent validation of photo metadata and image headers.

Graph orientation describes the original capture, not necessarily the downloaded
thumbnail. Only the downloaded file's own EXIF orientation controls its pixels.
These checks bound decoded size before Blender's native decoder is invoked;
the native decoder still validates image compression data.
"""
import json
from urllib.parse import urlsplit

if '.' in __package__:
    from ..imagery import image_data
else:  # standalone tests
    from imagery import image_data

MAX_SIDE, MAX_PIXELS = image_data.MAX_SIDE, image_data.MAX_PIXELS
MAX_PHOTO_BYTES = image_data.MAX_PHOTO_BYTES
MAX_METADATA_BYTES = 256 * 1024
_HOSTS = ('fbcdn.net', 'fbsbx.com', 'mapillary.com')
_BAD_METADATA = 'Mapillary did not return a valid photo download.'
_BAD_IMAGE = 'Mapillary returned an invalid or unsupported photo.'


def photo_url(content, image_id):
    """Return the selected image's HTTPS download URL and bounded attribution.

    Do not include provider payloads, signed URLs or JSON errors in diagnostics.
    The caller should keep the returned URL transient and omit API credentials
    when downloading the CDN resource.
    """
    try:
        if len(content) > MAX_METADATA_BYTES:
            raise ValueError()
        document = json.loads(content)
        if not isinstance(document, dict) or 'error' in document:
            raise ValueError()
        rows = document.get('data')
        if not isinstance(rows, list) or len(rows) != 1:
            raise ValueError()
        row = rows[0]
        if not isinstance(row, dict) or not isinstance(row.get('id'), (str, int)) or isinstance(row.get('id'), bool):
            raise ValueError()
        if str(row['id']) != str(image_id):
            raise ValueError()
        url = row.get('thumb_2048_url')
        if not isinstance(url, str) or not 1 <= len(url) <= 16384 or any(ord(c) < 33 or ord(c) == 127 for c in url):
            raise ValueError()
        parsed = urlsplit(url)
        host = (parsed.hostname or '').lower()
        if (parsed.scheme != 'https' or parsed.username is not None or parsed.password is not None
                or parsed.port not in (None, 443) or parsed.fragment
                or not any(host == allowed or host.endswith('.' + allowed) for allowed in _HOSTS)):
            raise ValueError()
        creator = row.get('creator')
        if isinstance(creator, dict):
            creator = creator.get('username') or creator.get('id') or ''
        if not isinstance(creator, (str, int)) or isinstance(creator, bool):
            creator = ''
        creator = ''.join(c for c in str(creator) if c.isprintable())[:256]
        return url, creator
    except (ValueError, TypeError, UnicodeError, RecursionError, OverflowError):
        raise ValueError(_BAD_METADATA) from None


def image_info(content):
    try:
        return image_data.image_info(content)
    except ValueError:
        raise ValueError(_BAD_IMAGE) from None
